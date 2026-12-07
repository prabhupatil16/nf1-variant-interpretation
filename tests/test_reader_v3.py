"""Reader version 3 and the shared resolver (tool version 0.2.1).

Found on 2026-12-06 by checking every scored name against the exon boundaries and against the bases
each paper printed: three names had been read as the wrong variant without any warning
(c.7892-7893delAA, c.3502-3519del, c.589-2A>G), one exon duplication had been called harmless
(c.6999+164_7126+180dup), and the 3' guess for old-style names such as c.932_933delG was often wrong.
"""
import csv
import subprocess
import sys
from pathlib import Path

import pytest

from nf1study import classify, exon_boundaries, hgvs_tools as h, resolve, vep_client

ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT / "data" / "cache" / "vep"


# ------------------------------------------------------------------------------- exon boundaries
def test_every_intron_has_both_edges():
    last, first = exon_boundaries.LAST_BASES, exon_boundaries.FIRST_BASES
    assert len(last) == len(first) == 56                       # 57 exons on the classic transcript
    assert [x + 1 for x in last] == list(first)
    assert list(last) == sorted(last)


def test_boundaries_in_the_longer_numbering_follow_the_shift_rule():
    last_c, first_c = h.boundaries("clinical")
    last_m, first_m = h.boundaries("mane")
    assert len(last_m) == len(first_m) == 57                   # one extra exon
    assert {x + 1 for x in last_m} == first_m
    assert (h.C_SHIFT_START in first_m) and (h.C_SHIFT_START + h.C_SHIFT - 1 in last_m)
    assert {x for x in last_c if x < h.C_SHIFT_START} <= last_m


@pytest.mark.skipif(not CACHE.exists() or len(list(CACHE.glob("*.json"))) < 3000, reason="stored Ensembl answers not present")
def test_boundaries_are_what_the_stored_answers_say():
    r = subprocess.run([sys.executable, str(ROOT / "tools" / "build_exon_boundaries.py"), "--check"], capture_output=True, text=True)
    assert r.returncode == 0, r.stdout + r.stderr


# ------------------------------------------------------------------------------- reading names
@pytest.mark.parametrize("typed, expected, word", [
    ("c.7892-7893delAA", "c.7892_7893del", "range"),
    ("c.3502-3519del", "c.3502_3519del", "range"),
    ("c.3721-3722 ins A", "c.3721_3722insA", "range"),
    ("c.6403insGA", "c.6403_6404insGA", "old-style insertion"),
    ("c.1260+5insA", "c.1260+5_1260+6insA", "old-style insertion"),
    ("c.1261-1insA", "c.1261-1_1261insA", "old-style insertion"),
    ("c.4316_17insCA", "c.4316_4317insCA", "short second position"),
    ("c.1722-14_1722-5del10", "c.1722-14_1722-5del", "base count"),
    ("c.1722-16_1727del22", "c.1722-16_1727del", "base count"),
    ("c.123del10", "c.123_132del", "old-style name"),
    ("c.203del4", "c.203_204+2del", "old-style name"),          # 204 is the last base of an exon
])
def test_more_old_style_names_are_read(typed, expected, word):
    out = h.read_variant_name(typed)
    assert out["status"] == "ok" and out["notations"] == [expected]
    assert any(word in rep for rep in out["repairs"])           # and the repair is written down


def test_a_real_intron_position_is_not_turned_into_a_range():
    # c.61 is the first base of an exon, so c.61-5185 is a place deep in the intron before it
    assert h.read_variant_name("c.61-5185A>G")["notations"] == ["c.61-5185A>G"]
    assert h.read_variant_name("c.61-5185A>G")["repairs"] == []
    out = h.read_variant_name("c.61-5185del")
    assert out["notations"] == ["c.61-5185del"]
    assert any("If the range c.61_5185 was meant" in rep for rep in out["repairs"])        # the other meaning is pointed out
    # a short stretch at the first base of an exon could be either: it goes to a person
    assert h.read_variant_name("c.1722-1727del")["status"] == "unreadable"


def test_positions_before_the_start_and_after_the_stop():
    assert h.read_variant_name("c.-12A>G")["notations"] == ["c.-12A>G"]
    assert h.read_variant_name("c.-22-5A>G")["notations"] == ["c.-22-5A>G"] and h.anchor_problems("c.-22-5A>G") == []
    assert h.read_variant_name("c.-5delAG")["notations"] == ["c.-5_-4del"]          # the numbers count down towards the start codon
    assert h.read_variant_name("c.-1delAT")["notations"] == ["c.-1_1del"]
    assert h.read_variant_name("c.*12insA")["notations"] == ["c.*12_*13insA"]
    assert h.read_variant_name("c.*3_*5del")["status"] == "ok"


def test_a_wrong_base_count_is_refused():
    out = h.read_variant_name("c.123_132del9")
    assert out["status"] == "unreadable" and "9 bases for 10 positions" in out["message"]


@pytest.mark.parametrize("name", ["c.61-5185_204+1599del", "c.4773-43151_8315-5891del", "c.6999+164_7126+180dup",
                                  "c.205_288del", "c.61_288del", "c.3497_3974del", "c.61-5185_288del", "c.205_288+50del"])
def test_exon_level_changes_with_breakpoints_are_structural(name):
    out = h.read_variant_name(name)
    assert out["status"] == "structural"
    assert classify.classify_structural(name, "") == "MULTI_EXON_CNV"


@pytest.mark.parametrize("name", ["c.888+100_889-50del", "c.1260+1604_1260+1610del", "c.1722-16_1727del",
                                  "c.204+1_204+4del", "c.205_287del", "c.206_288del", "c.2707_2850del", "c.2851-6_2851-3del"])
def test_changes_inside_one_intron_or_one_exon_are_not_structural(name):
    assert h.read_variant_name(name)["status"] == "ok"
    assert not h.spans_whole_exon(name)


def test_whole_gene_label_needs_both_ends_outside_the_gene():
    assert classify.classify_structural("c.(?_-383)_(*3522_?)del (whole NF1 deletion)") == "WHOLE_GENE_DELETION"
    assert classify.classify_structural("c.(?_-383)_(*3522_?)del") == "WHOLE_GENE_DELETION"
    assert classify.classify_structural("c.(?_-383-1)_(479 + 1_480-1)dup /Exon1-4dup") == "MULTI_EXON_CNV"
    assert classify.classify_structural("/", "LD-Type 1") == "WHOLE_GENE_DELETION"


# ------------------------------------------------------------------------------- exon edges
def test_intron_positions_must_count_from_an_exon_edge():
    assert h.anchor_problems("c.589-2A>G") == ["589-2"]
    assert h.anchor_problems("c.587-2A>G") == []
    assert h.anchor_problems("c.5609+5G>A", "clinical") == ["5609+5"] and h.anchor_problems("c.5609+5G>A", "mane") == []
    assert h.anchor_problems("c.-5-2A>G") == [] and h.anchor_problems("17:g.31229155C>T", "genomic") == []
    alts = h.alternative_readings("c.589-2A>G")
    assert [(a[1], a[3]) for a in alts] == [("c.587-2A>G", "boundary")]
    alts = h.alternative_readings("c.5609+5G>A")
    assert ("mane", "c.5609+5G>A") in [(a[0], a[1]) for a in alts]
    assert h.alternative_readings("c.587-2A>G") == []


# ------------------------------------------------------------------------------- printed bases
def test_printed_bases_are_kept_for_checking():
    out = h.read_variant_name("c.932_933delG")
    assert out["notations"] == ["c.933del"] and out["printed"][0]["within"] == ["933", "932"]
    out = h.read_variant_name("c.7000-1_7000dupG")
    assert out["notations"] == ["c.7000dup"] and out["printed"][0]["within"] == ["7000", "7000-1"]
    assert h.read_variant_name("c.945_946delGCinsAA")["printed"][0] == {"kind": "delins", "bases": "GC", "within": None}
    assert h.read_variant_name("c.2970_2972del")["printed"] == [None]
    assert h.read_variant_name("c.204delGGTA")["notations"] == ["c.204_204+3del"]       # 204 is the last base of an exon


def test_verify_printed():
    d = {"kind": "del", "bases": "AA", "within": None}
    assert h.verify_printed(d, "AA/-") is True and h.verify_printed(d, "G/-") is False
    assert h.verify_printed({"kind": "dup", "bases": "AAAT", "within": None}, "-/AATA") is True       # a rotation: same change
    assert h.verify_printed({"kind": "dup", "bases": "C", "within": None}, "-/G") is False
    assert h.verify_printed(d, "") is None and h.verify_printed(None, "AA/-") is None


def test_printed_alternatives():
    p = h.read_variant_name("c.932_933delG")["printed"][0]
    assert [n for n, _ in h.printed_alternatives("c.933del", p)] == ["c.932del"]
    p = {"kind": "dup", "bases": "AC", "within": None}
    assert [n for n, _ in h.printed_alternatives("c.4719_4720dup", p)] == ["c.4718_4719dup", "c.4720_4721dup", "c.4717_4718dup", "c.4721_4722dup"]


# ------------------------------------------------------------------------------- the spelling rule
def _row(cons, **kw):
    base = {"consequence": cons, "gnomad_exome_af": "", "gnomad_genome_af": "", "clinvar_sig": "", "clinvar_sig_this_allele": "",
            "rs_ids": "", "clinvar_ids": "", "hgvs_c_clin": "", "hgvs_c_mane": "", "hgvs_p_clin": "", "hgvs_p_mane": ""}
    base.update(kw)
    return base


def test_splice_signal_is_lost_only_if_both_spellings_say_so():
    std = _row("splice_donor_variant&coding_sequence_variant", hgvs_c_clin="c.2709_2850+2del")
    written = _row("inframe_deletion&splice_region_variant", hgvs_c_clin="c.2709_2850+2del", gnomad_genome_af=1e-6)
    m = vep_client.merge_lookups(std, written)
    assert m["consequence"] == "inframe_deletion&splice_region_variant" and m["spelling_note"] == "splice_signal_kept"
    assert m["hgvs_c_clin"] == "c.2709_2850+2del" and m["gnomad_genome_af"] == 1e-6
    # the other way round: as written the signal seems lost, the standard spelling shows it in place
    m = vep_client.merge_lookups(_row("splice_donor_5th_base_variant&intron_variant"), _row("splice_donor_variant&intron_variant"))
    assert m["consequence"] == "splice_donor_5th_base_variant&intron_variant" and m["spelling_note"] == "splice_signal_kept"
    # both agree: the standard spelling is kept, no note
    m = vep_client.merge_lookups(_row("splice_donor_variant"), _row("splice_donor_variant&frameshift_variant"))
    assert m["consequence"] == "splice_donor_variant" and m["spelling_note"] == ""


# ------------------------------------------------------------------------------- the resolver
def _rec(hgvsc, alleles, cons="frameshift_variant", hgvsp=""):
    t = {"transcript_id": vep_client.CLIN_TX, "hgvsc": f"{vep_client.CLIN_TX}.8:{hgvsc}", "consequence_terms": cons.split("&")}
    if hgvsp:
        t["hgvsp"] = f"ENSP00000348498.3:{hgvsp}"
    return {"input": hgvsc, "allele_string": alleles, "most_severe_consequence": cons.split("&")[0],
            "start": 1, "end": 1, "seq_region_name": "17", "transcript_consequences": [t]}


def _fetcher(answers, asked=None):
    def fetch(names):
        if asked is not None:
            asked.extend(names)
        return {n: answers.get(n, {"error": vep_client.PENDING}) for n in names}
    return fetch


def test_resolver_reads_the_old_style_name_where_the_printed_base_is():
    tx = vep_client.CLIN_TX
    answers = {f"{tx}:c.933del": _rec("c.933del", "A/-"), f"{tx}:c.932del": _rec("c.932del", "G/-")}
    rd = h.read_variant_name("c.932_933delG")
    res = resolve.resolve(rd["notations"][0], "clinical", _fetcher(answers), printed=rd["printed"][0])
    assert res["used"] == "c.932del" and res["flat"]["hgvs_c_clin"] == "c.932del" and not res["pending"]
    assert any(kind == "name_repaired" for kind, _ in res["notes"])
    # without the neighbour's lookup the row is used as written, flagged, and reported as waiting
    res = resolve.resolve(rd["notations"][0], "clinical", _fetcher({f"{tx}:c.933del": answers[f"{tx}:c.933del"]}), printed=rd["printed"][0])
    assert res["used"] == "c.933del" and res["pending"] and res["flags"] == ["printed_bases_differ"]


def test_resolver_never_sends_a_bad_intron_position_as_written():
    tx, asked = vep_client.CLIN_TX, []
    answers = {f"{tx}:c.587-2A>G": _rec("c.587-2A>G", "A/G", "splice_acceptor_variant")}
    res = resolve.resolve("c.589-2A>G", "clinical", _fetcher(answers, asked), auto_repair=True)
    assert f"{tx}:c.589-2A>G" not in asked
    assert res["used"] == "c.587-2A>G" and res["flat"]["consequence"] == "splice_acceptor_variant"
    # a person typing the name is shown the reading as a suggestion instead
    res = resolve.resolve("c.589-2A>G", "clinical", _fetcher(answers), auto_repair=False)
    assert res["flat"] is None and resolve.NOT_AT_EDGE in res["error"] and "c.587-2A>G" in res["suggestions"][0]
    # offline, with nothing stored: reported as waiting, not as an answer
    res = resolve.resolve("c.589-2A>G", "clinical", _fetcher({}), auto_repair=True)
    assert res["flat"] is None and res["pending"]


def test_resolver_reports_a_missing_second_lookup():
    tx = vep_client.CLIN_TX
    answers = {f"{tx}:c.2707_2850del": _rec("c.2709_2850+2del", "ACGT/-", "inframe_deletion")}
    res = resolve.resolve("c.2707_2850del", "clinical", _fetcher(answers))
    assert res["flat"] is not None and res["pending"] and res["notes"][0][0] == "pending"


@pytest.mark.skipif(not CACHE.exists() or len(list(CACHE.glob("*.json"))) < 3000, reason="stored Ensembl answers not present")
def test_real_cases_from_the_stored_answers():
    fetch = lambda names: vep_client.fetch(names, CACHE, offline=True)      # noqa: E731
    # the splice signal is still in place in all four; none may be called a canonical splice-site loss
    for typed in ("c.2707_2850del", "c.1527+1_1527+4delGTAA", "c.3708del", "c.204+1_204+4del"):
        rd = h.read_variant_name(typed)
        res = resolve.resolve(rd["notations"][0], rd["numbering"], fetch, printed=rd["printed"][0])
        cls = classify.classify(res["flat"])
        assert cls["class_final"] != "SPLICE_CANONICAL", typed
        assert any(kind == "spelling" for kind, _ in res["notes"]), typed
    # the paper prints C; the C is at 2033, not at the 3' end of the stated range
    rd = h.read_variant_name("c.2033_2034dupC")
    res = resolve.resolve(rd["notations"][0], "clinical", fetch, printed=rd["printed"][0])
    assert res["used"] == "c.2033dup"
    # the earlier repair still works: one position slip, settled by the protein change in the paper
    res = resolve.resolve("c.4538C>T", "clinical", fetch, paper_p="p.Arg1513*", auto_repair=True)
    assert res["used"] == "c.4537C>T" and res["notes"][0][0] == "name_repaired"


# ------------------------------------------------------------------------------- lookups cannot stall
def test_one_bad_name_cannot_hold_back_a_batch(tmp_path, monkeypatch):
    calls = []

    class R:
        def __init__(self, code, data):
            self.status_code, self._data, self.text = code, data, "refused"

        def json(self):
            return self._data

    def post(names, timeout, attempts):
        calls.append(list(names))
        if len(names) > 1:
            return None, "no connection to the lookup service: ReadTimeout"      # the batch as a whole fails
        if names[0] == "bad":
            return R(400, []), ""
        return R(200, [{"input": names[0], "ok": True}]), ""

    monkeypatch.setattr(vep_client, "_post", post)
    monkeypatch.setattr(vep_client.time, "sleep", lambda s: None)
    monkeypatch.setattr(vep_client, "_down_since", [None])
    monkeypatch.setattr(vep_client, "_silent", [0])
    out = vep_client.fetch(["a", "bad", "b"], tmp_path)
    assert out["a"]["ok"] and out["b"]["ok"] and "(HTTP 400)" in out["bad"]["error"]
    assert calls[0] == ["a", "bad", "b"] and sorted(c[0] for c in calls[1:]) == ["a", "b", "bad"]
    # the answers, and the refusal, are stored; a second call needs no request at all
    calls.clear()
    assert vep_client.fetch(["a", "bad", "b"], tmp_path) == out and calls == []


def test_scored_rows_name_their_paper_even_without_a_pubmed_number():
    table = ROOT / "data" / "scored" / "variants_scored.csv"
    if not table.exists():
        pytest.skip("no scored table on this machine")
    with open(table, newline="") as f:
        rows = list(csv.DictReader(f))
    assert rows and all(not part.startswith(":") for r in rows for part in r["sources"].split(";"))


def test_a_dead_service_is_given_up_on_quickly(tmp_path, monkeypatch):
    calls = []

    def post(names, timeout, attempts):
        calls.append(list(names))
        return None, "no connection to the lookup service: ConnectTimeout"

    monkeypatch.setattr(vep_client, "_post", post)
    monkeypatch.setattr(vep_client.time, "sleep", lambda s: None)
    monkeypatch.setattr(vep_client, "_down_since", [None])
    monkeypatch.setattr(vep_client, "_silent", [0])
    out = vep_client.fetch([f"n{i}" for i in range(40)], tmp_path)
    assert len(calls) == 3                                   # the batch, then two single names: three unanswered in a row
    assert all("no connection" in r["error"] for r in out.values()) and len(out) == 40
    assert list(tmp_path.glob("*.json")) == []               # nothing is stored for a name that got no answer
    # and the next lookups in the same run do not wait on the dead service again
    calls.clear()
    out = vep_client.fetch(["later1", "later2"], tmp_path)
    assert calls == [] and all("no connection" in r["error"] for r in out.values())
    monkeypatch.setattr(vep_client, "_down_since", [None])   # leave no trace for other tests
    monkeypatch.setattr(vep_client, "_silent", [0])


def test_one_slow_name_does_not_stop_the_others(tmp_path, monkeypatch):
    """Names are looked up one call at a time in resolve; a single name without an answer must not end the run."""
    class R:
        status_code, text = 200, ""

        def __init__(self, name):
            self._name = name

        def json(self):
            return [{"input": self._name, "ok": True}]

    def post(names, timeout, attempts):
        return (None, "no connection to the lookup service: ReadTimeout") if names[0] == "slow" else (R(names[0]), "")

    monkeypatch.setattr(vep_client, "_post", post)
    monkeypatch.setattr(vep_client.time, "sleep", lambda s: None)
    monkeypatch.setattr(vep_client, "_down_since", [None])
    monkeypatch.setattr(vep_client, "_silent", [0])
    assert "no connection" in vep_client.fetch(["slow"], tmp_path)["slow"]["error"]
    assert vep_client.fetch(["next"], tmp_path)["next"]["ok"]            # the following name is still asked, and answered
    assert vep_client._silent == [0]


def test_hyphen_is_not_read_as_a_range_when_it_could_be_an_intron_position_in_the_other_numbering():
    # c.4174 starts an exon in the longer numbering: 'c.4174-5000del' may be a deep-intron deletion named there.
    out = h.read_variant_name("c.4174-5000del")
    assert out["notations"] == ["c.4174-5000del"]                    # left as written ...
    kinds = {a[3] for a in h.alternative_readings("c.4174-5000del")}
    assert kinds == {"range", "numbering"}                           # ... and both readings go to the lookup to be settled
    # a long stretch is never taken for a range on the reader's own authority
    assert h.read_variant_name("c.3000-3500del")["notations"] == ["c.3000-3500del"]
    assert h.read_variant_name("c.3502-3519del")["notations"] == ["c.3502_3519del"]


# ------------------------------------------------------------------------------- after the independent check
def test_printed_bases_never_move_a_name_the_protein_change_confirms():
    """c.5154_5157(dupATCC), paper p.(His1720Ilefs*17): the position gives that protein change, so it stays put
    even though a neighbouring position happens to hold a rotation of the printed letters."""
    tx = vep_client.CLIN_TX
    answers = {f"{tx}:c.5154_5157dup": _rec("c.5154_5157dup", "-/ATTC", hgvsp="p.His1720IlefsTer17"),
               f"{tx}:c.5156_5159dup": _rec("c.5156_5159dup", "-/TCCA", hgvsp="p.Asn1721SerfsTer16"),
               f"{tx}:c.5153_5156dup": _rec("c.5153_5156dup", "-/CATT", hgvsp="p.His1720IlefsTer17"),
               f"{tx}:c.5155_5158dup": _rec("c.5155_5158dup", "-/TTCC", hgvsp="p.His1720IlefsTer17"),
               f"{tx}:c.5152_5155dup": _rec("c.5152_5155dup", "-/ACAT", hgvsp="p.His1720IlefsTer17")}
    rd = h.read_variant_name("c.5154_5157(dupATCC)")
    res = resolve.resolve(rd["notations"][0], "clinical", _fetcher(answers), paper_p="p.(His1720Ilefs*17)", printed=rd["printed"][0], auto_repair=True)
    assert res["used"] == "c.5154_5157dup" and res["flags"] == ["printed_bases_differ"] and not res["pending"]
    assert res["notes"][0][0] == "bases_differ"


def test_a_neighbour_needs_the_exact_letters_and_the_protein_change():
    tx = vep_client.CLIN_TX
    answers = {f"{tx}:c.4719_4720dup": _rec("c.4719_4720dup", "-/CC", hgvsp="p.Leu1574ProfsTer5"),
               f"{tx}:c.4718_4719dup": _rec("c.4718_4719dup", "-/AC", hgvsp="p.Leu1574HisfsTer12"),
               f"{tx}:c.4720_4721dup": _rec("c.4720_4721dup", "-/CA", hgvsp="p.Leu1574HisfsTer12"),      # a rotation: not accepted
               f"{tx}:c.4717_4718dup": _rec("c.4717_4718dup", "-/GA", hgvsp="p.Thr1573ArgfsTer6"),
               f"{tx}:c.4721_4722dup": _rec("c.4721_4722dup", "-/AT", hgvsp="p.Leu1574HisfsTer12")}
    rd = h.read_variant_name("c.4719_4720dup AC")
    # with the paper's protein change confirming the neighbour it is taken ...
    res = resolve.resolve(rd["notations"][0], "clinical", _fetcher(answers), paper_p="p.Leu1574Hisfs*12", printed=rd["printed"][0], auto_repair=True)
    assert res["used"] == "c.4718_4719dup"
    # ... and without a protein change in the source nothing is moved: the row is flagged for a person
    res = resolve.resolve(rd["notations"][0], "clinical", _fetcher(answers), printed=rd["printed"][0], auto_repair=True)
    assert res["used"] == "c.4719_4720dup" and res["flags"] == ["printed_bases_differ"]
    # nothing is decided while a neighbour is still unanswered
    part = {k: v for k, v in answers.items() if "4718" not in k}
    res = resolve.resolve(rd["notations"][0], "clinical", _fetcher(part), paper_p="p.Leu1574Hisfs*12", printed=rd["printed"][0], auto_repair=True)
    assert res["used"] == "c.4719_4720dup" and res["pending"]


def test_a_hyphen_at_the_first_base_of_an_exon_is_never_settled_silently():
    # without printed bases of the right length: to a person, in plain words
    for typed in ("c.889-890insA", "c.61-62del", "c.587-589del", "c.4174-4175insA"):
        out = h.read_variant_name(typed)
        assert out["status"] == "unreadable" and "two ways" in out["message"], typed
    # with printed bases the gene decides
    tx = vep_client.CLIN_TX
    rd = h.read_variant_name("c.61-62delAG")
    assert rd["notations"] == ["c.61-62_61-61del"] and rd["printed"][0]["or_range"] == "c.61_62del"
    as_range = {f"{tx}:c.61-62_61-61del": _rec("c.61-62_61-61del", "TT/-", "intron_variant"), f"{tx}:c.61_62del": _rec("c.61_62del", "AG/-")}
    res = resolve.resolve(rd["notations"][0], "clinical", _fetcher(as_range), printed=rd["printed"][0])
    assert res["used"] == "c.61_62del" and res["notes"][0][0] == "name_repaired"
    as_intron = {f"{tx}:c.61-62_61-61del": _rec("c.61-62_61-61del", "AG/-", "intron_variant"), f"{tx}:c.61_62del": _rec("c.61_62del", "CT/-")}
    res = resolve.resolve(rd["notations"][0], "clinical", _fetcher(as_intron), printed=rd["printed"][0])
    assert res["used"] == "c.61-62_61-61del" and res["notes"][0][0] == "name_checked"
    both = {f"{tx}:c.61-62_61-61del": _rec("c.61-62_61-61del", "AG/-", "intron_variant"), f"{tx}:c.61_62del": _rec("c.61_62del", "AG/-")}
    res = resolve.resolve(rd["notations"][0], "clinical", _fetcher(both), printed=rd["printed"][0])
    assert res["flat"] is None and "two ways" in res["error"]
    res = resolve.resolve(rd["notations"][0], "clinical", _fetcher({}), printed=rd["printed"][0])
    assert res["flat"] is None and res["pending"]


def test_a_repaired_name_that_covers_whole_exons_is_classed_by_the_exon_rule():
    asked = []
    res = resolve.resolve("c.6998+164_7126+180dup", "clinical", _fetcher({}, asked), auto_repair=True)
    assert res["structural"] and res["used"] == "c.6999+164_7126+180dup" and asked == []      # no lookup is made for it
    res = resolve.resolve("c.6998+164_7126+180dup", "clinical", _fetcher({}), auto_repair=False)
    assert not res["structural"] and "exon-level change" in res["suggestions"][0]             # a person is shown the reading


def test_no_decision_while_a_reading_is_unanswered():
    tx = vep_client.CLIN_TX
    # two readings exist for this name; one is answered and fits, the other has not been answered yet
    name = "c.4174-5000del"
    alts = h.alternative_readings(name)
    assert len(alts) == 2
    first = vep_client.lookup_name(alts[0][1], alts[0][0])
    res = resolve.resolve(name, "clinical", _fetcher({first: _rec(alts[0][1], "A/-")}), auto_repair=True)
    assert res["flat"] is None and res["pending"]


def test_an_error_reply_from_the_service_is_not_an_answer(tmp_path, monkeypatch):
    """HTTP 429 or 5xx for the second lookup: the row is reported as waiting, and nothing is stored."""
    tx = vep_client.CLIN_TX
    e = {"error": f"{vep_client.NO_SERVICE}: it replied with an error of its own (HTTP 429)"}
    assert vep_client.is_pending(e)
    answers = {f"{tx}:c.1527+1_1527+4del": _rec("c.1527+4_1527+7del", "GTAA/-", "splice_donor_variant")}
    res = resolve.resolve("c.1527+1_1527+4del", "clinical", lambda names: {n: answers.get(n, e) for n in names})
    assert res["pending"] and res["notes"][0][0] == "pending"


def test_a_service_that_was_down_is_tried_again_later(tmp_path, monkeypatch):
    calls = []

    class R:
        status_code, text = 200, ""

        def __init__(self, name):
            self._name = name

        def json(self):
            return [{"input": self._name, "ok": True}]

    state = {"up": False, "now": 1000.0}

    def post(names, timeout, attempts):
        calls.append(list(names))
        return (R(names[0]), "") if state["up"] else (None, f"{vep_client.NO_SERVICE}: no connection (ReadTimeout)")

    monkeypatch.setattr(vep_client, "_post", post)
    monkeypatch.setattr(vep_client.time, "sleep", lambda s: None)
    monkeypatch.setattr(vep_client.time, "time", lambda: state["now"])
    monkeypatch.setattr(vep_client, "_down_since", [None])
    monkeypatch.setattr(vep_client, "_silent", [0])
    for n in ("a", "b", "c"):
        assert vep_client.is_pending(vep_client.fetch([n], tmp_path)[n])
    calls.clear()
    assert vep_client.is_pending(vep_client.fetch(["d"], tmp_path)["d"]) and calls == []      # left alone for now
    state.update(up=True, now=1000.0 + vep_client.RETRY_AFTER + 1)
    assert vep_client.fetch(["d"], tmp_path)["d"]["ok"] and calls == [["d"]]                   # and tried again later
    monkeypatch.setattr(vep_client, "_down_since", [None])
    monkeypatch.setattr(vep_client, "_silent", [0])


def test_reader_details_found_by_the_independent_check():
    assert not h.is_structural("c.2409+1G>A p.?") and h.read_variant_name("c.2409+1G>A p.?")["notations"] == ["c.2409+1G>A"]
    assert h.is_structural("c.61-?_586+?del p.(Leu21Lysfs*9)")
    assert h.read_variant_name("c.[1466A>G];[5425C>T]")["notations"] == ["c.1466A>G", "c.5425C>T"]
    assert h.read_variant_name("c.[1466A>G;5425C>T]")["notations"] == ["c.1466A>G", "c.5425C>T"]
    assert h.read_variant_name("c.[5425C>T];[=]")["notations"] == ["c.5425C>T"]
    out = h.read_variant_name("c.1466A>G;5425C>T")
    assert out["notations"] == ["c.1466A>G"] and any("not read" in rep for rep in out["repairs"])
    assert h.read_variant_name("17:g.31229155C>T")["printed"] == [None] and h.read_variant_name("17-31229155-C-T")["printed"] == [None]
    assert h.range_length("c.61-5_61-10del") is None and h.range_length("c.61-10_61-5del") == 6


def test_protein_changes_are_compared_in_one_form():
    assert h.protein_same("p.(His1720Ilefs*17)", "p.His1720IlefsTer17")
    assert h.protein_same("H1720Ifs*17", "p.His1720IlefsTer17") and h.protein_same("p.His1720fs", "p.His1720IlefsTer17")
    assert not h.protein_same("p.Leu1574Hisfs*12", "p.Leu1574ProfsTer5")           # same residue, another frameshift
    assert h.protein_same("p.Arg1513*", "p.Arg1513Ter") and h.protein_same("R1513X", "p.Arg1513Ter")
    assert h.protein_same("p.Arg1809Cys", "R1809C") and not h.protein_same("p.Arg1809Cys", "p.Arg1809Leu")
    assert h.protein_same("p.S620_Y628dup", "p.Ser620_Tyr628dup")
    assert not h.protein_same("", "p.Arg1809Cys") and not h.protein_same("p.?", "p.Arg1809Cys")


def test_old_style_name_takes_the_position_that_holds_the_printed_base_even_if_both_give_the_same_protein():
    """c.2033_2034dupC, paper p.Ile679Aspfs*21 and r.2033dupc: both positions give that protein change;
    the printed base says which of the two the source means."""
    tx = vep_client.CLIN_TX
    answers = {f"{tx}:c.2034dup": _rec("c.2034dup", "-/G", hgvsp="p.Ile679AspfsTer21"),
               f"{tx}:c.2033dup": _rec("c.2033dup", "-/C", hgvsp="p.Ile679AspfsTer21")}
    rd = h.read_variant_name("c.2033_2034dupC")
    res = resolve.resolve(rd["notations"][0], "clinical", _fetcher(answers), paper_p="p.Ile679Aspfs*21", printed=rd["printed"][0], auto_repair=True)
    assert res["used"] == "c.2033dup" and res["notes"][0][0] == "name_repaired" and res["flags"] == []
    # but if only the position as written gives the source's protein change, it stays
    answers[f"{tx}:c.2033dup"] = _rec("c.2033dup", "-/C", hgvsp="p.Ile679ThrfsTer3")
    res = resolve.resolve(rd["notations"][0], "clinical", _fetcher(answers), paper_p="p.Ile679Aspfs*21", printed=rd["printed"][0], auto_repair=True)
    assert res["used"] == "c.2034dup" and res["flags"] == ["printed_bases_differ"]
