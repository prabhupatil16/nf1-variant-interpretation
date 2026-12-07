"""Benign-control test, checked without internet: a made-up transcript, made-up variants, a fake service."""
from nf1study import benign_controls as bc

TX = {"seq_region_name": "17", "Exon": [{"start": 100, "end": 200}, {"start": 300, "end": 400}, {"start": 500, "end": 600}],
      "Translation": {"start": 150, "end": 350}}


def rec(name, cons, am=None, ds=0.0, af=None, clin=None):
    alt = name[-1]
    t = {"transcript_id": "ENST00000356175", "consequence_terms": cons, "hgvsc": "ENST00000356175.8:c.1A>G",
         "spliceai": {"DS_AG": 0, "DS_AL": 0, "DS_DG": 0, "DS_DL": ds}}
    if am is not None:
        t["alphamissense"] = {"am_pathogenicity": am}
    co = {"id": "rs1"}
    if af is not None:
        co["frequencies"] = {alt: {"gnomade": af}}
    if clin:
        co["clin_sig_allele"] = clin
    return {"input": name, "allele_string": f"{name[-3]}/{alt}", "transcript_consequences": [t], "colocated_variants": [co]}


RECORDS = {
    "17:g.160A>G": rec("17:g.160A>G", ["missense_variant"], am=0.9, af=0.02),                       # common, tools alarm
    "17:g.161A>C": rec("17:g.161A>C", ["missense_variant"], am=0.1, af=0.005),                      # common, quiet
    "17:g.162C>T": rec("17:g.162C>T", ["synonymous_variant"], ds=0.6, af=0.002),                    # common, splice alarm
    "17:g.163G>A": rec("17:g.163G>A", ["missense_variant", "splice_region_variant"], am=0.2, ds=0.3,
                       af=2e-5, clin="A:benign;A:likely_benign;T:pathogenic"),                      # ClinVar benign, rare, edge
    "17:g.164G>T": rec("17:g.164G>T", ["missense_variant"], am=0.95, af=5e-5, clin="T:benign;T:uncertain_significance"),  # not a control
    "17:g.165T>C": rec("17:g.165T>C", ["missense_variant"], am=0.3, af=5e-4),                       # neither group
}


def test_windows_cover_coding_exons_only_with_flank():
    chrom, w = bc.coding_windows(TX, flank=20)
    assert chrom == "17" and w == [(130, 220), (280, 370)]          # exon 3 lies after the stop: left out
    assert bc.coding_windows(dict(TX, Exon=[{"start": 100, "end": 200}, {"start": 215, "end": 400}]), flank=20)[1] == [(130, 370)]


def test_only_single_letter_forward_strand_variants_are_named():
    feats = [{"alleles": ["A", "G", "T"], "start": 160, "end": 160, "strand": 1},
             {"alleles": ["A", "-"], "start": 170, "end": 170, "strand": 1},
             {"alleles": ["AT", "A"], "start": 171, "end": 172, "strand": 1},
             {"alleles": ["C", "T"], "start": 180, "end": 180, "strand": -1}]
    names, skipped = bc.snv_names("17", feats)
    assert names == ["17:g.160A>G", "17:g.160A>T"] and skipped == 3


def test_control_groups():
    assert bc.control_sources(0.02, set()) == ["common"]
    assert bc.control_sources(1e-3, {"benign"}) == ["common", "clinvar_benign"]
    assert bc.control_sources(9e-4, set()) == []
    assert bc.control_sources(None, {"benign", "likely_benign"}) == ["clinvar_benign"]
    assert bc.control_sources(None, {"benign", "uncertain_significance"}) == []
    assert bc.screen(RECORDS["17:g.163G>A"]) == (2e-5, {"benign", "likely_benign"})                 # only this allele's entries


def test_whole_run_with_a_fake_service_and_summary_arithmetic():
    refused = []

    def get_json(url):
        if "/lookup/id/" in url:
            return TX
        return [{"alleles": [n[-3], n[-1]], "start": int(n[5:8]), "end": int(n[5:8]), "strand": 1} for n in RECORDS] \
            if ":130-220" in url else []

    def post(names):
        if len(names) > 2:                       # the fake service refuses big batches: the code must halve them
            refused.append(len(names))
            return None
        return [RECORDS[n] for n in names]

    rows, counts = bc.run_gene("NF1", get_json, post, fetch=lambda names: {n: RECORDS[n] for n in names}, log=lambda *_: None)
    assert refused and counts == {"alleles_screened": 6, "answered": 6, "controls": 4, "features_skipped": 0}
    by = {r["name"]: r for r in rows}
    assert by["17:g.160A>G"]["alarm_tools_only"] == 1 and by["17:g.160A>G"]["alarm_final"] == 0     # the gate overrules
    assert by["17:g.162C>T"]["class_tools_only"] == "SPLICE_PREDICTED" and by["17:g.162C>T"]["alarm_splice_05"] == 1
    edge = by["17:g.163G>A"]
    assert (edge["alarm_splice_05"], edge["alarm_splice_edge_rule"], edge["rarer_than_gate"]) == (0, 1, 1)
    s = bc.summarize(rows)["NF1"]
    assert s["common"]["n"] == 3 and s["common"]["by_kind"] == {"missense": 2, "synonymous": 1}
    assert s["common"]["missense_alphamissense_0.564"]["false_alarms"] == 1 and s["common"]["missense_alphamissense_0.564"]["n"] == 2
    assert s["common"]["splicing_spliceai_0.5"] == {"false_alarms": 1, "n": 3, "rate": 0.3333, "ci95": s["common"]["splicing_spliceai_0.5"]["ci95"]}
    assert s["common"]["any_alarm_tools_only"]["false_alarms"] == 2 and s["common"]["any_alarm_after_frequency_gate"]["false_alarms"] == 0
    assert s["clinvar_benign"]["n"] == 1 and s["clinvar_benign_rarer_than_gate"]["n"] == 1
    assert s["clinvar_benign"]["splicing_exon_edge_rule"]["false_alarms"] == 1 and s["clinvar_benign"]["splicing_spliceai_0.5"]["false_alarms"] == 0


def test_spred1_has_no_gap_domain_split():
    r = dict(RECORDS["17:g.160A>G"])
    r["transcript_consequences"] = [dict(r["transcript_consequences"][0], transcript_id="ENST00000299084",
                                         domains=[{"db": "Pfam", "name": "PF00616"}])]
    assert bc.read_out("SPRED1", "x", r, ["common"], 0.02, set())["class_tools_only"] == "MISSENSE_DAMAGING_NONGRD"


def test_unexpected_answer_stops_with_a_clear_error():
    import pytest
    with pytest.raises(bc.ShapeError):
        bc.coding_windows({"seq_region_name": "17"})
    with pytest.raises(bc.ShapeError):
        bc.snv_names("17", [{"start": 1, "end": 1}])
