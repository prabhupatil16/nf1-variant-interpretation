"""The 'score everything in advance' job, checked without internet: a made-up gene and a fake lookup service.

The last test is the only one that touches real data: where tonight's stored answers are present, it sends
them through the batch path and checks that the table reproduces the benign-control table made on the Mac.
"""
import collections
import csv
import gzip
import json
import os
import socket
import subprocess
import sys
from pathlib import Path

import pytest

from nf1study import benign_controls as bc
from nf1study import classify, spred1_panel, vep_client
from nf1study import evidence_v02 as evidence
from nf1study import saturation as sat

ROOT = Path(__file__).resolve().parents[1]
FLANK = 5
TX = {"seq_region_name": "17", "strand": 1, "version": 3, "assembly_name": "GRCh38",
      "Exon": [{"start": 100, "end": 200}, {"start": 300, "end": 400}, {"start": 500, "end": 600}],
      "Translation": {"start": 150, "end": 350}}
SPANS = [(150, 200), (300, 350)]                 # the coding parts: c.1-51 and c.52-102
WINDOWS = [(145, 205), (295, 355)]               # the same with 5 bases either side
N_BASES = 122
AA = "ACDEFGHIKLMNPQRSTVWY"


def base_at(pos):
    return "ACGT"[(pos * 7 + pos // 3) % 4]


def seq(lo, hi):
    return "".join(base_at(p) for p in range(lo, hi + 1))


def fake_record(name, spliceai=True):
    """A made-up answer in the service's shape for one made-up change."""
    chrom, rest = name.split(":g.")
    pos, ref, alt = int(rest[:-3]), rest[-3], rest[-1]
    k = "ACGT".index(alt)
    ds, am, aa, p, protein = 0.0, None, None, None, None
    if 150 <= pos <= 200 or 300 <= pos <= 350:
        c = pos - 149 if pos <= 200 else pos - 248
        codon, phase = (c - 1) // 3 + 1, (c - 1) % 3
        ref_aa, alt_aa = AA[codon % 20], AA[(codon + 1 + k) % 20]
        if codon == 10 and phase == 0 and alt == "T":
            cons, aa, protein = ["stop_gained"], f"{ref_aa}/*", codon
        elif phase == 2 and alt in "AG":
            cons, aa, protein = ["synonymous_variant"], ref_aa, codon
        else:
            cons, aa, protein = ["missense_variant"], f"{ref_aa}/{alt_aa}", codon
            am = round(((codon * 37 + AA.index(alt_aa) * 11) % 100) / 100, 2)      # a property of the swap
            p = f"p.{ref_aa}{codon}{alt_aa}"
        if 198 <= pos <= 200 or 300 <= pos <= 302:
            cons.append("splice_region_variant")
            ds = ((pos * 13 + k * 7) % 10) / 10
        hc, exon, intron = f"c.{c}{ref}>{alt}", ("1/2" if pos <= 200 else "2/2"), None
        hm = hc if pos <= 200 else f"c.{c + 9}{ref}>{alt}"                          # the longer transcript counts on
    elif 201 <= pos <= 205:
        d = pos - 200
        cons = (["splice_donor_variant"] if d <= 2 else
                ["splice_donor_5th_base_variant", "intron_variant"] if d == 5 else ["splice_region_variant", "intron_variant"])
        ds = ((pos * 13 + k * 7) % 10) / 10
        hc = hm = f"c.51+{d}{ref}>{alt}"
        exon, intron = None, "1/1"
    elif 295 <= pos <= 299:
        d = 300 - pos
        cons = (["splice_acceptor_variant"] if d <= 2 else ["splice_polypyrimidine_tract_variant", "intron_variant"]
                + (["splice_region_variant"] if d == 3 else []))
        ds = ((pos * 13 + k * 7) % 10) / 10
        hc, hm = f"c.52-{d}{ref}>{alt}", f"c.61-{d}{ref}>{alt}"
        exon, intron = None, "1/1"
    elif pos < 150:
        cons, hc, exon, intron = ["5_prime_UTR_variant"], f"c.-{150 - pos}{ref}>{alt}", "1/2", None
        hm = hc
    else:
        cons, hc, exon, intron = ["3_prime_UTR_variant"], f"c.*{pos - 350}{ref}>{alt}", "2/2", None
        hm = hc
    tcs = []
    for tx, h in ((vep_client.CLIN_TX, hc), (vep_client.MANE_TX, hm)):
        t = {"transcript_id": tx, "consequence_terms": cons, "hgvsc": f"{tx}.1:{h}"}
        if spliceai:
            t["spliceai"] = {"DS_AG": 0, "DS_AL": 0, "DS_DG": 0, "DS_DL": ds, "DP_AG": 1, "DP_AL": 2, "DP_DG": 3, "DP_DL": 4}
        if exon:
            t["exon"] = exon
        if intron:
            t["intron"] = intron
        if aa:
            t["amino_acids"], t["protein_start"] = aa, protein + (3 if tx == vep_client.MANE_TX and pos > 200 else 0)
        if p:
            t["hgvsp"] = f"ENSP1.1:{p}"
        if am is not None:
            t["alphamissense"] = {"am_pathogenicity": am, "am_class": "likely_pathogenic" if am >= 0.564 else "ambiguous"}
        tcs.append(t)
    co = {"id": f"rs{pos}"}
    if pos % 17 == 0:
        co["frequencies"] = {alt: {"gnomade": 2e-3}}
    elif pos % 19 == 0:
        co["frequencies"] = {alt: {"gnomadg": 5e-6}}
    if pos % 23 == 0:
        co["clin_sig_allele"] = f"{alt}:benign"
    return {"input": name, "id": name, "allele_string": f"{ref}/{alt}", "start": pos, "end": pos, "strand": 1,
            "seq_region_name": chrom, "assembly_name": "GRCh38", "transcript_consequences": tcs, "colocated_variants": [co]}


class Service:
    """A fake Ensembl: coordinates, reference letters and lookups for the made-up gene."""

    def __init__(self, fail_after=None, refuse=(), spliceai=True, refuse_all=False, poison=(), blips=(), alphamissense=True,
                 no_am_at=()):
        self.fail_after, self.refuse, self.spliceai, self.refuse_all = fail_after, set(refuse), spliceai, refuse_all
        self.poison, self.blips, self.alphamissense, self.no_am_at = set(poison), set(blips), alphamissense, set(no_am_at)
        self.requests, self.answered, self.urls, self.sizes = 0, collections.Counter(), [], []

    def get_json(self, url):
        self.urls.append(url)
        if "/lookup/id/" in url:
            return TX
        if "/sequence/region/human/" in url:
            region = url.split("/sequence/region/human/")[1].split("?")[0]
            lo, hi = region.split(":")[1].split("..")
            return {"seq": seq(int(lo), int(hi)), "id": f"chromosome:GRCh38:17:{lo}:{hi}:1", "molecule": "dna"}
        raise RuntimeError("no answer from " + url)

    def post(self, names):
        self.requests += 1
        self.sizes.append(len(names))
        if self.fail_after is not None and self.requests > self.fail_after:
            raise sat.ServiceDown("HTTP 503")
        if self.requests in self.blips:                    # a passing failure of one request
            raise sat.ServiceDown("HTTP 502")
        if any(n in self.poison for n in names):           # a name the service never answers for, alone or in company
            raise sat.ServiceDown("no connection (ReadTimeout)")
        if self.refuse_all or any(n in self.refuse for n in names):
            return None
        self.answered.update(names)
        records = [fake_record(n, self.spliceai) for n in names]
        for rec in records:
            if not self.alphamissense or rec["start"] in self.no_am_at:
                for t in rec["transcript_consequences"]:
                    t.pop("alphamissense", None)
        return records


def go(tmp_path, service, **kw):
    lines = []
    kw.setdefault("flank", FLANK)
    kw.setdefault("batch", 50)
    res = sat.run("NF1", out_dir=tmp_path / "out", get_json=service.get_json, post=service.post, log=lines.append,
                  sleep=lambda s: None, pause=0, panel_dir=kw.pop("panel_dir", tmp_path / "no_panel"), **kw)
    return res, lines


def all_alleles():
    return sat.plan(WINDOWS, {w: seq(*w) for w in WINDOWS}, "17", "NF1", vep_client.MANE_TX, SPANS)


# ------------------------------------------------------------------ planning
def test_the_module_loads_without_any_network_library():
    code = "import sys; sys.path.insert(0, sys.argv[1]); import nf1study.saturation; print('requests' in sys.modules)"
    out = subprocess.run([sys.executable, "-I", "-c", code, str(ROOT / "src")], capture_output=True, text=True)
    assert out.stdout.strip() == "False", out.stderr


def test_three_changes_per_base_with_the_right_names_at_exon_edges_and_in_flanks():
    assert bc.coding_windows(TX, FLANK) == ("17", WINDOWS) and sat.coding_spans(TX) == SPANS
    alleles = all_alleles()
    assert len(alleles) == N_BASES * 3 == len({a["name"] for a in alleles})
    per_pos = collections.defaultdict(list)
    for a in alleles:
        per_pos[a["pos"]].append(a)
    assert sorted(per_pos) == list(range(145, 206)) + list(range(295, 356))
    for pos, three in per_pos.items():
        assert len(three) == 3 and {a["ref"] for a in three} == {base_at(pos)}
        assert sorted(a["alt"] for a in three) == sorted(set("ACGT") - {base_at(pos)})
        assert all(a["name"] == f"17:g.{pos}{a['ref']}>{a['alt']}" for a in three)
    assert [a["pos"] for a in alleles] == sorted(a["pos"] for a in alleles)             # genomic order
    where = {pos: (three[0]["in_coding_exon"], three[0]["bases_from_exon"], three[0]["window"]) for pos, three in per_pos.items()}
    assert where[145] == (0, 5, 1) and where[149] == (0, 1, 1) and where[150] == (1, 0, 1)      # 5' flank, first coding base
    assert where[200] == (1, 0, 1) and where[201] == (0, 1, 1) and where[205] == (0, 5, 1)      # donor side
    assert where[295] == (0, 5, 2) and where[299] == (0, 1, 2) and where[300] == (1, 0, 2)      # acceptor side
    assert where[350] == (1, 0, 2) and where[355] == (0, 5, 2)
    assert {a["gene"] for a in alleles} == {"NF1"} and {a["transcript"] for a in alleles} == {vep_client.MANE_TX}


def test_unknown_reference_letters_are_skipped_and_a_wrong_length_stops():
    ref = {WINDOWS[0]: "N" + seq(146, 205), WINDOWS[1]: seq(*WINDOWS[1])}
    assert len(sat.plan(WINDOWS, ref, "17")) == (N_BASES - 1) * 3
    with pytest.raises(sat.ShapeError):
        sat.plan(WINDOWS, {WINDOWS[0]: seq(145, 204), WINDOWS[1]: seq(*WINDOWS[1])}, "17")
    with pytest.raises(sat.ShapeError):
        sat.plan(WINDOWS, {WINDOWS[0]: seq(*WINDOWS[0])}, "17")


def test_trial_sample_is_spread_over_the_gene():
    alleles = all_alleles()
    pick = sat.spread(alleles, 30)
    assert len(pick) == 30 == len({a["name"] for a in pick})
    assert {a["window"] for a in pick} == {1, 2} and pick[0] is alleles[0]
    assert sat.spread(alleles, 10 ** 6) == alleles and sat.spread(alleles, None) == alleles


def test_reference_fetch_checks_the_answer_and_learns_which_spelling_works():
    calls = []

    def get_json(url):
        calls.append(url)
        region = url.split("/sequence/region/human/")[1].split("?")[0]
        if ".." in region:
            raise RuntimeError("HTTP 400")
        lo, hi = region.split(":")[1].split("-")
        return {"seq": seq(int(lo), int(hi)).lower()}
    ref = sat.fetch_reference("17", WINDOWS, get_json)
    assert ref == {w: seq(*w) for w in WINDOWS}
    assert len(calls) == 3                               # the failed spelling is tried once, not for every window
    with pytest.raises(sat.ShapeError):
        sat.fetch_reference("17", WINDOWS, lambda url: {"seq": "ACGT"})
    with pytest.raises(sat.ShapeError):
        sat.fetch_reference("17", WINDOWS[:1], lambda url: {"seq": seq(*WINDOWS[0]), "id": "chromosome:GRCh38:17:145:205:-1"})
    with pytest.raises(sat.ShapeError):
        sat.check_sequence({"seq": "ACGU"}, "17", 1, 4)


def test_reference_letters_are_compared_with_names_looked_up_earlier():
    alleles = all_alleles()
    good = [alleles[0]["name"], alleles[200]["name"], "17:g.999A>C", "9:g.150A>C", "nonsense"]
    assert sat.check_against_known(alleles, good) == (2, [])
    wrong = f"17:g.160{'A' if base_at(160) != 'A' else 'C'}>T"
    assert sat.check_against_known(alleles, good + [wrong]) == (3, [wrong])


# ------------------------------------------------------------------ the run: trial, interruption, continuation
def test_trial_then_interrupted_run_then_continuation_never_asks_twice(tmp_path):
    service = Service()
    res, lines = go(tmp_path, service, limit=30)
    out = tmp_path / "out"
    assert res["status"] == "trial_finished" and res["counts"] == {"planned": 366, "answered": 30, "missing": 336, "lookup_errors": 0}
    assert len(sat.read_table(out / "saturation_NF1_partial.csv")) == 30 and not (out / "saturation_NF1.csv").exists()
    assert any("TRIAL FINISHED" in x for x in lines) and "SpliceAI" in (out / "NOTICE.txt").read_text()
    saved = json.loads((out / "NF1" / "plan_flank5.json").read_text())
    assert saved["windows"] == [list(w) for w in WINDOWS] and saved["reference"][0]["seq"] == seq(*WINDOWS[0])
    assert saved["transcript"] == vep_client.MANE_TX and saved["lookup_options"] == vep_client.OPTIONS

    service.fail_after = service.requests + 2             # the service dies after two more requests
    res, lines = go(tmp_path, service, batch=40)          # a different request size on purpose
    assert res["status"] == "stopped" and "continues from here" in res["reason"]
    progress = json.loads((out / "NF1" / "progress.json").read_text())
    assert progress["status"] == "stopped" and progress["done"] == 30 + 80
    assert lines[-1].startswith("STOPPED (NF1)")
    urls_before = len(service.urls)

    service.fail_after = None
    res, lines = go(tmp_path, service)
    assert res["status"] == "finished" and lines[-1].startswith("FINISHED (NF1): all 366 possible single-letter changes have a row; 0 ")
    assert len(service.urls) == urls_before               # coordinates and letters came from the saved plan
    assert set(service.answered) == {a["name"] for a in all_alleles()} and max(service.answered.values()) == 1
    rows = sat.read_table(out / "saturation_NF1.csv")
    assert [r["name"] for r in rows] == [a["name"] for a in all_alleles()]
    assert list(rows[0]) == sat.COLUMNS
    assert not (out / "saturation_NF1_partial.csv").exists() and not (out / "saturation_NF1_summary_partial.json").exists()
    summary = json.loads((out / "saturation_NF1_summary.json").read_text())
    assert summary["complete"] is True and summary["counts"]["missing"] == 0 and summary["flank"] == 5
    assert json.loads((out / "NF1" / "progress.json").read_text())["status"] == "finished"

    asked = service.requests
    res, _ = go(tmp_path, service)                        # a further double-click asks nothing
    assert res["status"] == "finished" and service.requests == asked
    res, lines = go(tmp_path, service, resume=False)      # --fresh never throws stored answers away
    assert res["status"] == "stopped" and "Move that folder away" in res["reason"] and service.requests == asked


def test_a_batch_file_cut_short_is_looked_up_again(tmp_path):
    service = Service()
    assert go(tmp_path, service)[0]["status"] == "finished"
    raw = tmp_path / "out" / "NF1" / "raw"
    files = sat.batch_files(raw)
    with gzip.open(files[2], "rt") as f:
        lost = [r["input"] for r in json.load(f)["records"]]
    files[2].write_bytes(files[2].read_bytes()[:200])     # as if the computer went to sleep mid-write
    (raw / "batch_00999.json.gz.part").write_bytes(b"left over")
    service.answered.clear()
    res, lines = go(tmp_path, service)
    assert res["status"] == "finished" and sorted(service.answered) == sorted(lost)
    assert any("cannot be read" in x for x in lines)
    assert len(sat.read_table(tmp_path / "out" / "saturation_NF1.csv")) == 366


def test_refused_names_become_rows_that_say_so_and_can_be_retried(tmp_path):
    names = [a["name"] for a in all_alleles()]
    bad = {names[7], names[250]}
    service = Service(refuse=bad)
    res, _ = go(tmp_path, service)
    assert res["status"] == "finished" and res["counts"]["lookup_errors"] == 2
    assert max(service.answered.values()) == 1 and set(service.answered) == set(names) - bad
    rows = {r["name"]: r for r in sat.read_table(tmp_path / "out" / "saturation_NF1.csv")}
    assert len(rows) == 366 and all(rows[n]["lookup_error"] == sat.REFUSED and rows[n]["class_final"] == "" for n in bad)
    asked = service.requests
    assert go(tmp_path, service)[0]["status"] == "finished" and service.requests == asked      # refusals are not asked again
    service.refuse = set()
    res, _ = go(tmp_path, service, retry_refused=True)                                         # unless asked to
    assert res["counts"]["lookup_errors"] == 0
    rows = {r["name"]: r for r in sat.read_table(tmp_path / "out" / "saturation_NF1.csv")}
    assert all(rows[n]["lookup_error"] == "" and rows[n]["class_final"] for n in bad)          # the real answer wins


def test_names_that_do_not_fit_the_gene_stop_the_run_early(tmp_path):
    res, _ = go(tmp_path, Service(refuse_all=True))
    assert res["status"] == "stopped" and "do not fit the gene" in res["reason"]
    assert len(sat.names_done(tmp_path / "out" / "NF1" / "raw")) < 150


def test_answers_without_spliceai_scores_are_not_stored(tmp_path):
    res, _ = go(tmp_path, Service(spliceai=False))
    assert res["status"] == "stopped" and "SpliceAI" in res["reason"]
    assert sat.batch_files(tmp_path / "out" / "NF1" / "raw") == []
    assert go(tmp_path, Service(spliceai=False), allow_missing_scores=True)[0]["status"] == "finished"


def test_answers_without_alphamissense_scores_are_not_stored(tmp_path):
    service = Service(alphamissense=False)
    res, _ = go(tmp_path, service)
    assert res["status"] == "stopped" and "AlphaMissense" in res["reason"] and "--allow-missing-scores" in res["reason"]
    assert sat.batch_files(tmp_path / "out" / "NF1" / "raw") == [] and service.requests == sat.AM_GAP_LIMIT
    assert go(tmp_path, Service(alphamissense=False), allow_missing_scores=True)[0]["status"] == "finished"


def test_a_short_stretch_without_alphamissense_scores_does_not_block_the_run(tmp_path):
    """A part of a gene that the score does not cover must not stop the job for good: the requests are
    held back only until scores come back with a later request, then everything is stored."""
    service = Service(no_am_at=range(150, 180))            # two whole requests of 50 without a single score
    res, lines = go(tmp_path, service)
    assert res["status"] == "finished" and res["counts"]["lookup_errors"] == 0 and max(service.answered.values()) == 1
    rows = sat.read_table(tmp_path / "out" / "saturation_NF1.csv")
    gap = [r for r in rows if r["kind"] == "missense" and 150 <= int(r["pos"]) < 180]
    assert gap and all(r["am_score"] == "" and "missense_without_alphamissense_score" in r["flags"] for r in gap)
    rules = sat.summarise(rows)["rules"]
    assert rules["missense_without_alphamissense_score"] == len(gap)
    assert rules["missense_without_alphamissense_score_by_window"] == {"1": len(gap)}          # and where they are
    assert any(f"{len(gap)} missense changes have no AlphaMissense score" in x for x in lines)
    assert res["tally"]["missense"] - res["tally"]["missense_with_am"] == len(gap)
    # the same stretch at the very end of the list is stored as well (the run ends while requests are held back)
    res, _ = go(tmp_path / "end", Service(no_am_at=range(320, 351)))
    assert res["status"] == "finished" and res["counts"]["missing"] == 0


# ------------------------------------------------------------------ requests that get no answer
def test_one_name_the_service_never_answers_cannot_stop_or_stall_the_run(tmp_path):
    """What stopped the bulk scoring on 2026-12-06: one name took a whole request down with it."""
    names = [a["name"] for a in all_alleles()]
    for bad in (names[3], names[170], names[-1]):          # in the very first request, in the middle, at the end
        out = tmp_path / bad.replace(":", "_").replace(">", "_")
        service = Service(poison={bad})
        res, lines = go(out, service)
        assert res["status"] == "finished", (bad, res.get("reason"))
        assert res["counts"] == {"planned": 366, "answered": 366, "missing": 0, "lookup_errors": 1}
        assert set(service.answered) == set(names) - {bad}
        assert res["trouble"]["left_out"] == [bad] and 2 <= res["trouble"]["failed_requests"] <= 9
        # nothing is asked twice, except one already-answered name after each failure, to see that the service is there
        assert sum(k - 1 for k in service.answered.values()) <= res["trouble"]["failed_requests"]
        assert service.requests <= 8 + 3 * 9               # eight ordinary requests; halving 50 names takes six cuts
        rows = {r["name"]: r for r in sat.read_table(out / "out" / "saturation_NF1.csv")}
        assert rows[bad]["lookup_error"] == sat.NO_ANSWER_IN_TIME and rows[bad]["class_final"] == ""
        assert sum(1 for r in rows.values() if r["lookup_error"]) == 1
        assert any("cutting it in half" in x for x in lines) and any("1 name(s) never got an answer" in x for x in lines)
        # the name is asked alone at the very end, once more, and the pieces get smaller on the way there
        assert service.sizes[-1] == 1 and min(service.sizes) == 1 and max(service.sizes) == 50
        asked = service.requests
        assert go(out, service)[0]["status"] == "finished" and service.requests == asked       # not asked again by itself
        service.poison = set()
        res, _ = go(out, service, retry_refused=True)                                          # unless asked to
        assert res["counts"]["lookup_errors"] == 0
        assert sat.read_table(out / "out" / "saturation_NF1.csv")[names.index(bad)]["class_final"]


def test_a_passing_failure_loses_nothing(tmp_path):
    names = [a["name"] for a in all_alleles()]
    service = Service(blips={3})                           # the third request fails once; the service is fine
    res, lines = go(tmp_path, service)
    assert res["status"] == "finished" and res["counts"]["lookup_errors"] == 0
    assert set(service.answered) == set(names) and res["trouble"] == {"failed_requests": 1, "left_out": []}
    assert sum(1 for k in service.answered.values() if k == 2) == 1          # the one name asked to see the service is there
    assert len(sat.read_table(tmp_path / "out" / "saturation_NF1.csv")) == 366
    assert any("every name got its answer in the end" in x for x in lines)


def test_a_service_that_is_down_from_the_start_stops_the_run_at_once(tmp_path):
    service = Service(fail_after=0)
    res, lines = go(tmp_path, service)
    assert res["status"] == "stopped" and "stopped answering" in res["reason"] and "single names got no answer either" in res["reason"]
    assert service.requests <= 4 and sat.batch_files(tmp_path / "out" / "NF1" / "raw") == []
    service.fail_after = None
    assert go(tmp_path, service)[0]["status"] == "finished"                  # a later start simply does the work


def test_a_service_that_goes_down_is_told_apart_from_one_bad_name():
    names = [a["name"] for a in all_alleles()][:120]
    stored, calls = [], []

    def post(chunk):
        calls.append(list(chunk))
        if len(calls) > 2:
            raise sat.ServiceDown("HTTP 503")
        return [fake_record(n) for n in chunk]
    with pytest.raises(sat.ServiceDown) as e:
        sat.lookup(names, post, batch=40, pause=0, on_batch=lambda asked, answers, s: stored.extend(answers), sleep=lambda s: None)
    assert "answered before" in str(e.value)
    assert len(stored) == 80 and calls[2] == names[80:120] and calls[3] == [names[79]]      # the probe: the latest answered name
    assert len(calls) == 4                                 # no cutting in half once the service itself is down


def test_a_service_that_fails_again_and_again_is_left_alone():
    names = [a["name"] for a in all_alleles()]
    calls = []

    def post(chunk):                                       # answers single names only: every larger request fails
        calls.append(len(chunk))
        if len(chunk) > 1:
            raise sat.ServiceDown("HTTP 502")
        return [fake_record(n) for n in chunk]
    with pytest.raises(sat.ServiceDown) as e:
        sat.lookup(names, post, batch=50, pause=0, sleep=lambda s: None, max_failed=12)
    assert "13 requests got no answer in this run" in str(e.value)
    assert len(calls) < 60                                 # it gave up early instead of asking 366 names one by one
    assert sat.MAX_FAILED_REQUESTS >= 5 * 9                # room for several names at fault in one run


def test_one_request_to_the_service(monkeypatch):
    """post_full against a stand-in for the 'requests' library: what counts as an answer, a refusal, a failure."""
    import types
    log, waits = [], []

    class Reply:
        def __init__(self, status, data=None, headers=None):
            self.status_code, self._data, self.headers, self.text = status, data, headers or {}, ""

        def json(self):
            if self._data is ValueError:
                raise ValueError("not json")
            return self._data

    class Boom(Exception):
        pass
    script = []

    def post(url, json=None, headers=None, timeout=None):
        log.append((url, json, timeout))
        step = script.pop(0)
        if step is Boom:
            raise Boom("timed out")
        return step
    monkeypatch.setitem(sys.modules, "requests", types.SimpleNamespace(post=post, RequestException=Boom))
    monkeypatch.setattr(sat.time, "sleep", waits.append)

    script[:] = [Reply(200, [{"input": "a"}])]
    assert sat.post_full(["a"]) == [{"input": "a"}]
    url, body, timeout = log[-1]
    assert url == f"{vep_client.SERVER}/vep/human/hgvs" and timeout == sat.TIMEOUT
    assert body == dict(vep_client.OPTIONS, hgvs_notations=["a"])              # the request every lookup in the project sends
    script[:] = [Reply(400)]
    assert sat.post_full(["a"]) is None and waits == []                       # a refusal is an answer: no retry
    script[:] = [Reply(503), Boom, Reply(200, [{"input": "a"}])]
    assert sat.post_full(["a"]) == [{"input": "a"}] and waits == [5, 10]      # two failures, then the answer
    waits.clear()
    script[:] = [Reply(429, headers={"Retry-After": "42"}), Reply(200, [])]
    assert sat.post_full(["a"]) == [] and waits == [42.0]                     # asked to slow down: it does
    waits.clear()
    script[:] = [Reply(500), Reply(200, ValueError), Reply(200, {"error": "x"})]
    with pytest.raises(sat.ServiceDown):
        sat.post_full(["a"])
    assert waits == [5, 10] and script == []                                  # three tries, no wait after the last
    waits.clear()
    script[:] = [Boom]
    with pytest.raises(sat.ServiceDown):
        sat.post_quick(["a"])                                                  # the short form: one try, shorter patience
    assert waits == [] and log[-1][2] == sat.QUICK_TIMEOUT < sat.TIMEOUT


def test_the_real_requests_against_a_stand_in_service_on_this_machine(tmp_path, monkeypatch):
    """Everything above replaces the two functions that talk to the service. Here they are the real ones
    (the 'requests' library, the addresses, the request body, the reading of each kind of reply), pointed at
    a small web server inside this test that answers for the made-up gene. Nothing leaves the machine."""
    pytest.importorskip("requests")
    import threading
    from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
    from urllib.parse import unquote
    names = [a["name"] for a in all_alleles()]
    refused, silent = names[40], names[300]
    seen = {"gets": [], "bodies": [], "sizes": []}

    class Handler(BaseHTTPRequestHandler):
        def log_message(self, *a):
            pass

        def reply(self, code, obj):
            body = json.dumps(obj).encode()
            self.send_response(code)
            self.send_header("Content-Type", "application/json")
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)

        def do_GET(self):
            path = unquote(self.path)
            seen["gets"].append(path)
            if path.startswith(f"/lookup/id/{vep_client.MANE_TX}?expand=1"):
                return self.reply(200, TX)
            if path.startswith("/sequence/region/human/17:") and ".." in path:
                lo, hi = path.split("/sequence/region/human/17:")[1].split("?")[0].split(":")[0].split("..")
                return self.reply(200, {"seq": seq(int(lo), int(hi)), "id": f"chromosome:GRCh38:17:{lo}:{hi}:1", "molecule": "dna"})
            return self.reply(404, {"error": "page not found"})                # the three optional /info pages

        def do_POST(self):
            body = json.loads(self.rfile.read(int(self.headers["Content-Length"])))
            asked = body.pop("hgvs_notations")
            seen["bodies"].append(body)
            seen["sizes"].append(len(asked))
            if self.path != "/vep/human/hgvs":
                return self.reply(404, {"error": "page not found"})
            if silent in asked:
                return self.reply(504, {"error": "gateway time-out"})
            if refused in asked:
                return self.reply(400, {"error": "Unable to parse HGVS notation"})
            return self.reply(200, [fake_record(n) for n in asked])

    server = ThreadingHTTPServer(("127.0.0.1", 0), Handler)
    threading.Thread(target=server.serve_forever, daemon=True).start()
    try:
        monkeypatch.setattr(vep_client, "SERVER", f"http://127.0.0.1:{server.server_address[1]}")
        for k in ("NO_PROXY", "no_proxy"):
            monkeypatch.setenv(k, "127.0.0.1,localhost")
        monkeypatch.setattr(sat.time, "sleep", lambda s: None)               # the waits between tries
        lines = []
        res = sat.run("NF1", flank=FLANK, out_dir=tmp_path / "out", batch=50, pause=0, log=lines.append,
                      sleep=lambda s: None, panel_dir=tmp_path / "no_panel")
    finally:
        server.shutdown()
        server.server_close()
    assert res["status"] == "finished", res.get("reason")
    assert res["counts"] == {"planned": 366, "answered": 366, "missing": 0, "lookup_errors": 2}
    rows = {r["name"]: r for r in sat.read_table(tmp_path / "out" / "saturation_NF1.csv")}
    assert rows[refused]["lookup_error"] == sat.REFUSED and rows[silent]["lookup_error"] == sat.NO_ANSWER_IN_TIME
    assert all(r["class_final"] for n, r in rows.items() if n not in (refused, silent))
    assert seen["gets"][0].startswith(f"/lookup/id/{vep_client.MANE_TX}?expand=1")
    assert [g.split("?")[0] for g in seen["gets"][1:3]] == ["/sequence/region/human/17:145..205:1", "/sequence/region/human/17:295..355:1"]
    assert all(b == vep_client.OPTIONS for b in seen["bodies"])              # the request every lookup in the project sends
    assert max(seen["sizes"]) == 50 and seen["sizes"][-1] == 1
    saved = json.loads((tmp_path / "out" / "NF1" / "plan_flank5.json").read_text())
    assert saved["service"] == {k: "not available (RuntimeError)" for k in ("data", "rest", "software")}   # optional, never fatal
    assert any("cutting it in half" in x for x in lines) and lines[-1].startswith("FINISHED (NF1): all 366")


def test_a_trial_also_rechecks_the_known_answers(tmp_path):
    cfg, alleles = sat.gene_config("NF1"), all_alleles()
    sample = {a["name"] for a in sat.spread(alleles, 30)}
    inside = next(a for a in alleles if a["name"] not in sample and 150 <= a["pos"] <= 200)
    panel = tmp_path / "panel"
    panel.mkdir()
    row = sat.table_row(cfg, inside, fake_record(inside["name"]))
    cols = ["id", "hgvs_c_clin", "hgvs_p_clin", "hgvs_c_mane", "chrom", "start", "end", "alleles", "am_score", "ds_ag", "ds_al", "ds_dg", "ds_dl"]
    rows = [dict({k: row[k] for k in cols[1:]}, id="P01"),
            dict({k: row[k] for k in cols[1:]}, id="P02", start=9999, end=9999),                 # a place outside the windows
            dict({k: row[k] for k in cols[1:]}, id="P03", end=int(row["start"]) + 2, alleles="AAT/-")]   # not a single letter
    with open(panel / "vep_lookups_2026-12-05.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols); w.writeheader(); w.writerows(rows)
    assert sat.panel_names(panel) == [inside["name"], f"17:g.9999{inside['ref']}>{inside['alt']}"]
    assert sat.panel_names(tmp_path / "nowhere") == []
    picked = sat.trial_sample(alleles, 30, sat.panel_names(panel))
    assert len(picked) == 31 and inside in picked and [a["pos"] for a in picked] == sorted(a["pos"] for a in picked)
    assert sat.trial_sample(alleles, None, [inside["name"]]) == alleles

    service = Service()
    res, lines = go(tmp_path, service, limit=30, panel_dir=panel)
    assert res["status"] == "trial_finished" and res["counts"]["answered"] == 31 and inside["name"] in service.answered
    assert res["agreement"]["known_answer_panel"] == {"compared": 1, "differences": 0, "first_differences": []}
    assert any("known-answer panel" in x for x in lines)
    text = (panel / "vep_lookups_2026-12-05.csv").read_text().replace(f",{row['am_score']},", ",0.999,")
    (panel / "vep_lookups_2026-12-05.csv").write_text(text)                  # the stored value no longer matches
    res, _ = go(tmp_path, service, limit=30, panel_dir=panel)
    assert res["differences"] == 1 and res["agreement"]["known_answer_panel"]["first_differences"][0][:2] == ["P01", "am_score"]


def test_wrong_reference_letters_stop_before_any_lookup(tmp_path):
    panel = tmp_path / "panel"
    panel.mkdir()
    wrong = f"17:g.160{'A' if base_at(160) != 'A' else 'C'}>T"
    (panel / "benign_controls_NF1.csv").write_text("name\n" + wrong + "\n")
    service = Service()
    res, _ = go(tmp_path, service, panel_dir=panel)
    assert res["status"] == "stopped" and "disagree" in res["reason"] and service.requests == 0


def test_a_second_start_waits_for_a_run_that_is_still_alive(tmp_path):
    gdir = tmp_path / "out" / "NF1"
    gdir.mkdir(parents=True)
    alive = {"status": "running", "pid": os.getppid(), "host": socket.gethostname(), "started": sat._now(), "updated": sat._now()}
    (gdir / "progress.json").write_text(json.dumps(alive))
    service = Service()
    res, lines = go(tmp_path, service)
    assert res["status"] == "stopped" and "another run" in res["reason"] and service.requests == 0
    assert json.loads((gdir / "progress.json").read_text()) == alive                     # the live run's file is untouched
    (gdir / "progress.json").write_text(json.dumps(dict(alive, updated="2026-01-01 00:00:00 UTC")))   # silent for months
    assert go(tmp_path, Service())[0]["status"] == "finished"
    (gdir / "progress.json").write_text(json.dumps(dict(alive, pid=4190000 + 4321)))     # a process that is gone
    assert go(tmp_path, Service())[0]["status"] == "finished"


# ------------------------------------------------------------------ rows, summary, map
def test_rows_come_from_the_projects_own_functions(tmp_path, monkeypatch):
    seen = {"classify": 0, "evidence": 0}
    real_classify, real_evidence = classify.classify, evidence.evidence_codes

    def spy_classify(row):
        seen["classify"] += 1
        return real_classify(row)

    def spy_evidence(row, cls=None):
        seen["evidence"] += 1
        return real_evidence(row, cls)
    monkeypatch.setattr(classify, "classify", spy_classify)
    monkeypatch.setattr(evidence, "evidence_codes", spy_evidence)
    cfg = sat.gene_config("NF1")
    alleles = all_alleles()
    rows = [sat.table_row(cfg, a, fake_record(a["name"])) for a in alleles]
    assert seen == {"classify": 366, "evidence": 366}
    monkeypatch.undo()
    for a, row in zip(alleles, rows):
        rec = fake_record(a["name"])
        flat = bc.flatten_for("NF1", rec)
        cls = classify.classify(flat)
        assert (row["class_tools_only"], row["class_final"], row["splice_call"], row["flags"]) == \
               (cls["class_tools_only"], cls["class_final"], cls["splice_call"], cls["flags"])
        ev = evidence.evidence_codes(flat, cls)
        assert row["evidence_codes"] == ";".join(f"{c['code']}:{c['strength']}" for c in ev["codes"])
        assert (row["points_min"], row["points_max"]) == (ev["points_min"], ev["points_max"])
        old = bc.read_out("NF1", a["name"], rec, [], None, set())          # the benign-control test's own read-outs
        assert (row["call_missense_am"], row["call_splice_05"], row["call_splice_edge_rule_candidate"], row["call_splice_02"]) == \
               (old["alarm_missense_am"], old["alarm_splice_05"], old["alarm_splice_edge_rule"], old["alarm_splice_02"])
        assert row["kind"] == old["kind"] and row["hgvs_c_clin"] == old["hgvs_c"]
    classes = collections.Counter(r["class_final"] for r in rows)
    assert {"NULL_TRUNCATING", "SPLICE_CANONICAL", "SPLICE_PREDICTED", "MISSENSE_TOLERATED", "MISSENSE_AMBIGUOUS",
            "NO_PREDICTED_EFFECT", "REGULATORY_NOT_ASSESSED", "BENIGN_BY_FREQUENCY"} <= set(classes)
    assert classes["MISSENSE_DAMAGING_NONGRD"] > 0 and classes["MISSENSE_DAMAGING_GRD"] == 0   # no GAP domain in the fake

    path = tmp_path / "t.csv"                             # through the file and back: a stored row needs no lookup
    sat.write_table(path, rows)
    for a, back in zip(alleles, sat.read_table(path)):
        flat, again = bc.flatten_for("NF1", fake_record(a["name"])), sat.as_flat(back)
        assert set(again) == set(flat)
        assert all(sat._same(flat[k], again[k]) for k in flat), a["name"]
        cls = classify.classify(again)
        assert (cls["class_final"], cls["flags"], cls["splice_call"]) == (back["class_final"], back["flags"], back["splice_call"])
        assert ";".join(f"{c['code']}:{c['strength']}" for c in evidence.evidence_codes(again, cls)["codes"]) == back["evidence_codes"]


def test_an_answer_about_another_gene_is_flagged():
    cfg = sat.gene_config("SPRED1")
    row = sat.table_row(cfg, all_alleles()[0], fake_record(all_alleles()[0]["name"]))       # NF1 transcripts only
    assert "does not mention this gene" in row["lookup_error"]


def test_summary_counts_and_the_missense_map(tmp_path):
    assert go(tmp_path, Service())[0]["status"] == "finished"
    rows = sat.read_table(tmp_path / "out" / "saturation_NF1.csv")
    s = sat.summarise(rows)
    assert s["changes"] == s["with_an_answer"] == 366 and s["in_coding_exons"] == 102 * 3
    for key in ("by_kind", "by_consequence", "by_class_tools_only", "by_class_final", "by_category", "by_splice_call"):
        assert sum(s[key].values()) == 366, key
    mis = [r for r in rows if r["kind"] == "missense"]
    r = s["rules"]
    assert r["missense_alphamissense_0.564"] == {"called": sum(float(x["am_score"]) >= 0.564 for x in mis), "n": len(mis)}
    assert r["missense_below_0.34"]["called"] == sum(float(x["am_score"]) < 0.34 for x in mis)
    assert sum(r["missense_clingen_bands"].values()) == len(mis) and r["missense_without_alphamissense_score"] == 0
    assert r["canonical_splice_sites"] == 4 * 3                   # two bases either side of the one intron in the windows
    noncanon = [x for x in rows if x["kind"] != "canonical_site"]
    assert r["splicing_spliceai_0.5"] == {"called": sum(float(x["spliceai_max"]) >= 0.5 for x in noncanon), "n": len(noncanon)}
    edge = sum(float(x["spliceai_max"]) >= 0.5 or ("exon_edge_position" in x["flags"] and float(x["spliceai_max"]) >= 0.2) for x in noncanon)
    assert r["splicing_exon_edge_rule_candidate"]["called"] == edge
    assert r["splicing_spliceai_0.5"]["called"] < edge <= r["splicing_spliceai_0.2"]["called"]
    assert r["above_frequency_gate"] == sum(1 for x in rows if x["gnomad_exome_af"] == "0.002") > 0
    assert r["tool_called_damaging_but_too_common"] == sum("tool_called_damaging_but_too_common" in x["flags"] for x in rows)
    assert sum(s["evidence_codes"].values()) == sum(len([c for c in x["evidence_codes"].split(";") if c]) for x in rows)
    stored = json.loads((tmp_path / "out" / "saturation_NF1_summary.json").read_text())["summary"]
    assert stored == json.loads(json.dumps(s))                    # the file holds this summary

    matrix = sat.missense_matrix(rows)
    assert sum(m["n_dna_changes"] for m in matrix) == len(mis)
    assert len(matrix) == len({(x["protein_pos_mane"], x["amino_acids"]) for x in mis}) < len(mis)   # some swaps have two DNA routes
    assert all(m["am_scores_differ"] == 0 for m in matrix)
    two = next(m for m in matrix if m["n_dna_changes"] == 2)
    routes = [x for x in mis if x["protein_pos_mane"] == str(two["protein_pos_mane"]) and x["amino_acids"] == f"{two['ref_aa']}/{two['alt_aa']}"]
    assert float(two["max_spliceai"]) == max(float(x["spliceai_max"]) for x in routes)
    assert sorted(two["dna_changes"].split("|")) == sorted(x["hgvs_c_clin"] for x in routes)
    order = [(int(m["protein_pos_mane"]), m["alt_aa"]) for m in matrix]
    assert order == sorted(order)
    on_disk = sat.read_table(tmp_path / "out" / "saturation_NF1_missense_matrix.csv")
    assert len(on_disk) == len(matrix) and list(on_disk[0]) == sat.MATRIX_COLUMNS
    assert s["missense_map"]["amino_acid_swaps"] == len(matrix)


def test_instant_lookup_keeps_the_two_numberings_apart(tmp_path):
    assert go(tmp_path, Service())[0]["status"] == "finished"
    idx = sat.index(sat.read_table(tmp_path / "out" / "saturation_NF1.csv"))
    in_exon2 = next(a for a in all_alleles() if a["pos"] == 320)
    c = 320 - 248
    clin, mane = f"c.{c}{in_exon2['ref']}>{in_exon2['alt']}", f"c.{c + 9}{in_exon2['ref']}>{in_exon2['alt']}"
    assert idx["clinical"][clin]["name"] == in_exon2["name"] == idx["mane"][mane]["name"] == idx["genomic"][in_exon2["name"]]["name"]
    assert idx["mane"].get(clin, {}).get("name") != in_exon2["name"]          # the same letters mean another change there


def test_agreement_with_lookups_made_earlier(tmp_path):
    cfg, alleles = sat.gene_config("NF1"), all_alleles()
    rows = [sat.table_row(cfg, a, fake_record(a["name"])) for a in alleles]
    panel = tmp_path / "panel"
    panel.mkdir()
    old = [bc.read_out("NF1", a["name"], fake_record(a["name"]), ["common"], None, set()) for a in alleles[::7]]
    old.append(dict(old[0], name="17:g.999A>C"))                              # not in the table: ignored
    with open(panel / "benign_controls_NF1.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(old[0])); w.writeheader(); w.writerows(old)
    first = next(r for r in rows if r["kind"] == "missense")
    known = {k: first[k] for k in ("hgvs_c_clin", "hgvs_p_clin", "hgvs_c_mane", "start", "alleles", "am_score", "ds_ag", "ds_al", "ds_dg", "ds_dl")}
    with open(panel / "vep_lookups_2026-12-05.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["id"] + list(known)); w.writeheader(); w.writerow(dict(known, id="P01"))
    got = sat.compare_with_earlier(rows, "NF1", panel)
    assert got["benign_controls"] == {"compared": len(old) - 1, "differences": 0, "first_differences": [], "final_class_differs": 0}
    assert got["known_answer_panel"] == {"compared": 1, "differences": 0, "first_differences": []}
    lines = (panel / "vep_lookups_2026-12-05.csv").read_text().replace(str(first["am_score"]), "0.999")
    (panel / "vep_lookups_2026-12-05.csv").write_text(lines)
    got = sat.compare_with_earlier(rows, "NF1", panel)
    assert got["known_answer_panel"]["differences"] == 1 and got["known_answer_panel"]["first_differences"][0][:2] == ["P01", "am_score"]
    assert "known_answer_panel" not in sat.compare_with_earlier(rows, "SPRED1", panel)


# ------------------------------------------------------------------ genes, estimates, command line
def test_gene_configuration_reuses_what_the_project_already_defines():
    nf1 = sat.gene_config("NF1")
    assert (nf1["coords_tx"], nf1["clin"], nf1["mane"], nf1["gap_domain"], nf1["rules_note"]) == \
           (vep_client.MANE_TX, vep_client.CLIN_TX, vep_client.MANE_TX, True, "")
    spred1 = sat.gene_config("SPRED1")
    assert spred1["coords_tx"] == spred1["clin"] == spred1["mane"] == spred1_panel.TX == bc.GENES["SPRED1"]["coords_tx"]
    assert spred1["gap_domain"] is False and "NF1" in spred1["rules_note"]

    def gene_lookup(url):
        assert "/lookup/symbol/homo_sapiens/LZTR1" in url
        return {"Transcript": [{"id": "ENST_MADE_UP_1", "is_canonical": 1, "biotype": "protein_coding"},
                               {"id": "ENST_MADE_UP_2", "is_canonical": 0, "biotype": "protein_coding"},
                               {"id": "ENST_MADE_UP_3", "is_canonical": 1, "biotype": "retained_intron"}]}
    other = sat.gene_config("LZTR1", get_json=gene_lookup)                     # resolved when the job runs, not typed
    assert other["coords_tx"] == other["clin"] == other["mane"] == "ENST_MADE_UP_1" and other["gap_domain"] is False
    assert sat.gene_config("LZTR1", transcript="ENST_GIVEN")["clin"] == "ENST_GIVEN"
    with pytest.raises(sat.ShapeError):
        sat.gene_config("LZTR1")
    with pytest.raises(sat.ShapeError):
        sat.gene_config("LZTR1", get_json=lambda url: {"Transcript": []})
    with pytest.raises(sat.ShapeError):
        sat.gene_config("LZTR1", get_json=lambda url: {"id": "x"})
    rec = fake_record(all_alleles()[0]["name"])
    rec["transcript_consequences"][0]["transcript_id"] = "ENST_GIVEN"
    rec["transcript_consequences"][0]["domains"] = [{"db": "Pfam", "name": "PF00616"}]
    flat = sat.flatten_with(sat.gene_config("LZTR1", transcript="ENST_GIVEN"), rec)
    assert flat["hgvs_c_clin"] and flat["in_rasgap_domain"] == 0               # the GAP-domain split is NF1's alone
    assert (vep_client.CLIN_TX, vep_client.MANE_TX) == ("ENST00000356175", "ENST00000358273")   # the switch is put back


def test_estimates_use_the_measured_pace():
    e = sat.estimate(10840 * 3)                           # the 58 windows the Mac reported on 2026-12-06
    assert e["alleles"] == 32520 and e["requests"] == 326 and 40 <= e["minutes"] <= 50
    assert sat.estimate(0)["requests"] == 0 and sat.estimate(101)["requests"] == 2
    assert e["stored_answers_mb"] * sat.COMPRESSION == pytest.approx(e["raw_answers_mb_before_compression"], abs=sat.COMPRESSION)
    assert e["table_mb"] == round(32520 * sat.BYTES_PER_TABLE_ROW / 1e6)


def test_the_double_click_file_and_the_write_up_say_what_the_code_says():
    launcher = ROOT / "run_saturation.command"
    cmd = launcher.read_text()
    assert subprocess.run(["bash", "-n", str(launcher)], capture_output=True).returncode == 0
    trial, full = cmd.index('--gene "$GENE" --limit 200'), cmd.rindex('-m nf1study.saturation --gene "$GENE"')
    assert trial < cmd.index('if [ "$CODE" -ne 0 ]') < full                # the trial first; the full run only if it passed
    assert "tee -a" in cmd and "data/saturation/saturation_console.txt" in cmd and "PYTHONUNBUFFERED=1" in cmd
    assert "caffeinate" in cmd and 'GENE="${1:-NF1}"' in cmd
    e20, e50 = sat.estimate(10840 * 3), sat.estimate(14320 * 3)
    assert f"= {e20['alleles']:,} changes, in {e20['requests']} requests" in cmd
    assert f"about {e20['stored_answers_mb']} MB of compressed answers" in cmd and f"about\n#            {e20['table_mb']} MB" in cmd
    assert 40 <= e20["minutes"] <= 46 and "about 45 minutes" in cmd        # the time the header promises
    report = (ROOT / "REPORT_SATURATION.md").read_text()
    for text in (f"| Single-letter changes | {e20['alleles']:,} | {e50['alleles']:,} |",
                 f"| Requests of 100 | {e20['requests']} | {e50['requests']} |",
                 f"| Stored answers, compressed | about {e20['stored_answers_mb']} MB | about {e50['stored_answers_mb']} MB |",
                 f"| The table | about {e20['table_mb']} MB | about {e50['table_mb']} MB |",
                 f"adds {e50['alleles'] - e20['alleles']:,} changes", "about 45 minutes | about 1 hour",
                 "free for\n  academic and not-for-profit use only", "must read AlphaMissense's licence terms"):
        assert text in report, text
    assert 55 <= e50["minutes"] <= 62 and round(e50["minutes"] - e20["minutes"]) == 14
    spred1 = sat.estimate(1615 * 3)                       # 7 windows, 1,615 bases: the Mac's console, 2026-12-06
    assert f"{spred1['alleles']:,} changes, about 7 minutes" in report and 6 <= spred1["minutes"] <= 7
    assert sat.NOTICE.count("SpliceAI") >= 1 and "AlphaMissense" in sat.NOTICE


def test_table_can_be_rebuilt_from_stored_answers_without_internet(tmp_path, capsys):
    assert go(tmp_path, Service())[0]["status"] == "finished"
    table = tmp_path / "out" / "saturation_NF1.csv"
    before = table.read_bytes()
    table.write_text("spoiled")
    assert sat.main(["--gene", "NF1", "--flank", "5", "--out", str(tmp_path / "out"), "--table-only"]) == 0
    assert table.read_bytes() == before and "FINISHED (NF1)" in capsys.readouterr().out
    assert sat.main(["--gene", "NF1", "--flank", "9", "--out", str(tmp_path / "out"), "--table-only"]) == 2


# ------------------------------------------------------------------ real stored answers, where present
CACHE = ROOT / "data" / "cache" / "vep"
CONTROLS = ROOT / "data" / "panel" / "benign_controls_NF1.csv"


@pytest.mark.skipif(not (CACHE.exists() and CONTROLS.exists()), reason="stored Ensembl answers not present")
def test_real_stored_answers_give_the_same_numbers_through_the_batch_path(tmp_path):
    names = [r["name"] for r in sat.read_table(CONTROLS)][::5]
    names = [n for n in names if vep_client._cache_file(CACHE, n).exists()]
    if len(names) < 50:
        pytest.skip("too few stored answers on this machine")
    alleles = []
    for n in names:
        chrom, rest = n.split(":g.")
        alleles.append({"name": n, "gene": "NF1", "transcript": vep_client.MANE_TX, "chrom": chrom, "pos": int(rest[:-3]),
                        "ref": rest[-3], "alt": rest[-1], "window": "", "in_coding_exon": "", "bases_from_exon": ""})
    raw = tmp_path / "raw"
    sat.lookup(names, lambda chunk: [json.loads(vep_client._cache_file(CACHE, n).read_text()) for n in chunk],
               on_batch=lambda asked, answers, seconds: sat.write_batch(raw, answers), sleep=lambda s: None, pause=0)
    rows, counts = sat.build_rows(sat.gene_config("NF1"), alleles, raw)
    assert counts == {"planned": len(names), "answered": len(names), "missing": 0, "lookup_errors": 0}
    got = sat.compare_with_earlier(rows, "NF1")
    assert got["benign_controls"]["compared"] == len(names)
    assert got["benign_controls"]["differences"] == 0 and got["benign_controls"]["final_class_differs"] == 0
    assert all(r["spliceai_max"] != "" for r in rows)
