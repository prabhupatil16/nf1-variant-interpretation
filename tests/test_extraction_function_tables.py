"""Lab-measured function tables: the extraction must reproduce the totals the papers state."""
import collections
import csv
from pathlib import Path

from nf1study import analyze_function, extract_function_tables as ex

ROOT = Path(__file__).resolve().parents[1]


def test_thomas_2012_matches_the_paper():
    rows = ex.thomas()
    study = [r for r in rows if r["group_reported"] == "study variant"]
    assert len(rows) == 17 and len(study) == 15                       # 15 variants + 2 positive controls
    lost = sorted(r["protein_change"] for r in study if r["function_lost"] == "yes")
    kept = sorted(r["protein_change"] for r in study if r["function_lost"] == "no")
    assert len(lost) == 10 and len(kept) == 5                         # "Ten of the 15 ... five"
    assert kept == ["p.Gln1336Arg", "p.Glu1327Gly", "p.Ile1307Val", "p.Lys1409Glu", "p.Pro1412Arg"]   # named in the Results text
    assert all(r["function_lost"] == "yes" for r in rows if r["group_reported"] == "positive control")


def test_long_2022_matches_the_paper():
    rows = ex.long2022()
    assert len(rows) == 29                                            # "a panel of 29 NF1 variant cDNAs"
    groups = collections.Counter(r["group_reported"] for r in rows)
    assert groups == {"Likely benign": 3, "Splice": 2, "Mild": 4, "Severe": 4, "Unknown": 7, "Nonsense": 9}
    # the 16 variants the Results text lists as significantly impaired
    listed = {"p.Met992del", "p.Met1149Val", "p.Leu847Pro", "p.Arg1276Gln", "p.Lys1423Glu", "p.Cys379Arg", "p.Leu1490Pro",
              "p.Asp1623Gly", "p.Ser1997Arg", "p.Leu2317Pro", "p.Arg192Ter", "p.Arg461Ter", "p.Arg681Ter", "p.Arg816Ter",
              "p.Arg1276Ter", "p.Arg1306Ter"}
    assert {r["protein_change"] for r in rows if r["function_lost"] == "yes"} == listed
    assert any("disagree" in r["notes"] for r in rows if r["dna_change"] == "c.7648A>T")


def test_douben_2023_main_text_subset():
    rows = {r["protein_change"]: r for r in ex.douben()}
    assert len(rows) == 29
    assert rows["p.Gly1277Arg"]["function_lost"] == "yes" and rows["p.Asp1217Glu"]["function_lost"] == "no"
    assert rows["p.Met1149Val"]["function_lost"] == "no" and rows["p.Arg1809Cys"]["function_lost"] == "yes"
    assert rows["p.Thr1199Ile"]["function_lost"] == "intermediate"
    assert sum(1 for r in rows.values() if r["dna_change"]) == 3      # the rest wait for Supplementary Table S2


def test_files_on_disk_are_current():
    for name, rows in (("function_thomas2012.csv", ex.thomas()), ("function_long2022.csv", ex.long2022()),
                       ("function_douben2023.csv", ex.douben())):
        disk = list(csv.DictReader(open(ROOT / "data" / "extracted" / name, newline="")))
        assert [(r["dna_change"], r["protein_change"], r["function_lost"]) for r in disk] == \
               [(r["dna_change"], r["protein_change"], r["function_lost"]) for r in rows]


def test_analysis_on_made_up_values():
    rows = [dict(dna_change=d, type_reported="Missense", function_lost=c, source_pmid=s, protein_change="p.x")
            for d, c, s in (("c.1A>C", "yes", "1"), ("c.2A>C", "no", "1"), ("c.3A>C", "yes", "1"), ("c.3A>C", "no", "2"),
                            ("c.4A>C", "intermediate", "1"), ("c.5A>C", "yes", "1"), ("c.6A>C", "no", "1"))]
    scored = {k: {"consequence": "missense_variant", "am_score": v} for k, v in
              (("c.1A>C", 0.99), ("c.2A>C", 0.05), ("c.3A>C", 0.9), ("c.4A>C", 0.9), ("c.6A>C", 0.7))}
    res = analyze_function.analyse(rows, scored, panel={"c.9A>C"})
    assert res["conflict"] == ["c.3A>C"] and res["intermediate"] == ["c.4A>C"] and res["not_looked_up"] == ["c.5A>C"]
    p = res["primary_alphamissense_0.564"]
    assert (p["tp"], p["fn"], p["tn"], p["fp"]) == (1, 0, 1, 1)
    assert res["secondary_clingen_bands"] == {"lost": {"PP3_strong": 1}, "kept": {"BP4_moderate": 1, "none": 1}}
