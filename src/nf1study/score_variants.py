"""Stage 2 runner (needs open internet).

1. Re-pulls the 22 known-answer variants live and checks them against the values stored on 2026-12-05.
   If this check fails, the run stops: the parser or the service has changed.
2. Scores every unique variant found in data/extracted/*.csv, applies the written rules,
   and writes data/scored/variants_scored.csv plus a list of variants that need a human look.

Version 0.2: names are read by hgvs_tools.read_variant_name. Two variants written in one cell are
both scored, a name that does not fit the gene is repaired only when exactly one neighbouring name
reproduces the protein change the paper reports, and every repair is listed in reader_notes.csv.
Version 0.2.1: every name goes through resolve.resolve, the same checks the single report uses
(intron positions must count from an exon edge; printed bases must be the gene's bases), and a row
whose second lookup is still missing in an offline run is listed as waiting instead of passing silently.

Run from the project folder:  python -m nf1study.score_variants
   --offline   use saved answers only        --out DIR   write the tables elsewhere (trial runs)
"""
import csv
import re
import sys
from pathlib import Path

from . import classify, hgvs_tools, resolve, vep_client

ROOT = Path(__file__).resolve().parents[2]
STORED = ROOT / "data" / "panel" / "vep_lookups_2026-12-05.csv"
EXTRACTED = ROOT / "data" / "extracted"
SCORED = ROOT / "data" / "scored"
CACHE = ROOT / "data" / "cache" / "vep"


def read(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def same(a, b, tol=1e-3):
    try:
        return abs(float(a) - float(b)) <= tol
    except (TypeError, ValueError):
        return str(a or "") == str(b or "")


def regression_check(offline=False):
    stored = read(STORED)
    notes = [f"{vep_client.CLIN_TX}:{r['hgvs_c_clin']}" for r in stored]
    live = vep_client.fetch(notes, CACHE, offline=offline)
    bad = []
    for r, n in zip(stored, notes):
        rec = live[n]
        if "error" in rec:
            bad.append((r["id"], "lookup failed", rec["error"])); continue
        flat = vep_client.flatten(rec)
        for k in ("hgvs_p_clin", "hgvs_c_mane", "start", "am_score", "ds_ag", "ds_al", "ds_dg", "ds_dl"):
            if not same(flat[k], r[k]):
                bad.append((r["id"], k, f"stored {r[k]!r} vs live {flat[k]!r}"))
    return bad


def protein_note(paper_p, flat):
    """Compare the protein change a paper reports with the one the annotator derives from the DNA name.

    Returns (kind, text). kind 'review' needs a person; the other kinds are explained differences.
    """
    rp, cp = hgvs_tools.first_p_position(paper_p), hgvs_tools.first_p_position(flat["hgvs_p_clin"])
    if not rp or not cp or rp == cp:
        return None, ""
    cons = classify.terms(flat)
    paper_shows_loss = bool(re.search(r"fs|\*|Ter|del|dup|ins", paper_p or ""))
    if paper_shows_loss and cons & {"missense_variant", "synonymous_variant"}:
        return "rna_level", f"the paper reports the RNA-level result ({paper_p}); the DNA-level name is {flat['hgvs_p_clin']}"
    if cons & {"stop_gained"} and re.search(r"fs|del", paper_p or ""):
        return "rna_level", f"the paper reports the RNA-level result ({paper_p}); the DNA-level name is {flat['hgvs_p_clin']}"
    if cons & classify.TRUNCATING_TERMS and abs(rp - cp) <= 2:
        return "naming", f"residue number differs by {abs(rp - cp)} from the paper ({paper_p} vs {flat['hgvs_p_clin']})"
    if hgvs_tools.mane_to_clin_p(rp) == cp:
        return "numbering", f"the paper uses the longer-transcript numbering ({paper_p} = {flat['hgvs_p_clin']})"
    return "review", f"paper says residue {rp}, annotator says {cp}"


def main(argv=None):
    argv = list(argv if argv is not None else sys.argv[1:])
    offline = "--offline" in argv
    out_dir = Path(argv[argv.index("--out") + 1]) if "--out" in argv else SCORED   # --out DIR: write elsewhere (trial runs)
    fetch = lambda names: vep_client.fetch(names, CACHE, offline=offline, say=print)   # noqa: E731
    bad = regression_check(offline)
    if bad:
        print("REGRESSION CHECK FAILED - live values differ from the stored known-answer values:")
        for b in bad:
            print("   ", *b)
        sys.exit(1)
    print("Regression check passed: 22 lookups match the stored values.")

    variants = {}
    for f in sorted(EXTRACTED.glob("*.csv")):
        for r in read(f):
            raw = r.get("dna_change", "")
            if not raw or raw == "/":
                continue
            if (r.get("gene") or "NF1").strip().upper() != "NF1":
                continue        # another gene's variants (SPRED1 has its own panel) must never be read as NF1 names
            key = (raw, r.get("type_reported", ""))
            variants.setdefault(key, {"sources": set(), "protein_reported": r.get("protein_change", "")})
            # a paper without a PubMed number is named by its PMC number, or by the table's file name
            paper = r.get("source_pmid") or r.get("source_pmcid") or f.stem
            variants[key]["sources"].add(f"{paper}:{r['table']}")
    out_dir.mkdir(parents=True, exist_ok=True)
    rows, review, notes, todo = [], [], [], []

    def structural(raw, typ, meta):
        rows.append({"dna_change_reported": raw, "class_final": classify.classify_structural(raw, typ),
                     "class_tools_only": "", "flags": "structural_by_rule", "sources": ";".join(sorted(meta["sources"]))})

    for (raw, typ), meta in variants.items():
        if hgvs_tools.is_structural(raw, typ):
            structural(raw, typ, meta)
            continue
        rd = hgvs_tools.read_variant_name(raw)
        if rd["status"] == "no_variant":
            notes.append({"dna_change_reported": raw, "kind": "no_variant", "note": "no variant reported for this patient"})
            continue
        if rd["status"] == "structural":
            structural(raw, typ, meta)
            for rep in rd["repairs"]:
                notes.append({"dna_change_reported": raw, "kind": "structural", "note": rep})
            continue
        if rd["status"] != "ok":
            review.append({"dna_change_reported": raw, "reason": rd["message"]})
            continue
        for rep in rd["repairs"]:
            notes.append({"dna_change_reported": raw, "kind": "name_tidied", "note": rep})
        printed = rd.get("printed") or []
        for i, n in enumerate(rd["notations"]):
            todo.append((raw, typ, meta, n, i, len(rd["notations"]), rd["numbering"], printed[i] if i < len(printed) else None))
    # one request for everything that is sound as written; the rest is looked up name by name in resolve
    fetch([vep_client.lookup_name(n, num) for _, _, _, n, _, _, num, _ in todo if not hgvs_tools.anchor_problems(n, num)])
    for raw, typ, meta, n, i, count, numbering, printed in todo:
        # two variants in one cell: the protein names are split the same way where possible
        paper_p = meta["protein_reported"]
        if count > 1:
            parts = re.findall(r"p\.\S+", paper_p)
            paper_p = parts[i] if len(parts) == count else ""
        # the numbering the name was written in decides which transcript it is looked up on
        res = resolve.resolve(n, numbering, fetch, paper_p=paper_p, printed=printed, auto_repair=True)
        for kind, text in res["notes"]:
            notes.append({"dna_change_reported": raw, "kind": kind, "note": text})
        if res["structural"]:
            structural(raw, typ, meta)          # read correctly, the name covers whole exons: classed by rule
            continue
        if res["flat"] is None:
            reason = res["error"]
            if res["suggestions"]:
                reason += " Names that do fit the gene: " + "; ".join(res["suggestions"]) + "."
            review.append({"dna_change_reported": raw, "reason": reason}); continue
        flat = res["flat"]
        flat.pop("spelling_note", None)
        flat.update(classify.classify(flat))
        if res["flags"]:
            flat["flags"] = ";".join([x for x in flat["flags"].split(";") if x] + res["flags"])
        if res["pending"]:
            review.append({"dna_change_reported": raw, "reason": "scored, but a second lookup is still missing: needs one run with internet"})
        flat["dna_change_reported"] = raw
        flat["notation_used"] = res["used"]
        flat["protein_reported"] = meta["protein_reported"]
        flat["sources"] = ";".join(sorted(meta["sources"]))
        kind, text = protein_note(paper_p, flat)
        if kind == "review":
            review.append({"dna_change_reported": raw, "reason": text})
        elif kind:
            notes.append({"dna_change_reported": raw, "kind": kind, "note": text})
        rows.append(flat)
    cols = sorted({k for r in rows for k in r})
    with open(out_dir / "variants_scored.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols); w.writeheader(); w.writerows(rows)
    with open(out_dir / "needs_review.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["dna_change_reported", "reason"]); w.writeheader(); w.writerows(review)
    with open(out_dir / "reader_notes.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["dna_change_reported", "kind", "note"]); w.writeheader(); w.writerows(notes)
    print(f"Scored {len(rows)} variant entries; {len(review)} need a human look; {len(notes)} reader notes. Output in {out_dir}")


if __name__ == "__main__":
    main()
