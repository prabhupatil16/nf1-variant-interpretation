"""Score the splicing answer-key variants with AlphaGenome 2 (Google DeepMind API).

Plan: PLAN_SPLICE_PREDICTORS.md, predictor 4. Runs on Dr Patil's Mac (the API needs his network
and his key). The key is read from the file in external/ and is never printed or written anywhere.

Input : data/splice_compare/variants_vcf_style.csv (GRCh38, 1-based, VCF-style; made from chr17.fa)
Output: data/splice_compare/alphagenome.csv, data/splice_compare/alphagenome_log.txt

Scores kept per variant, NF1 gene only (gene-mask scorers, whole gene body):
  ag_splice_sites      largest raw score, SPLICE_SITES scorer (change in donor/acceptor probability)
  ag_site_usage        largest raw score, SPLICE_SITE_USAGE scorer
  ag_junctions         largest raw score, SPLICE_JUNCTIONS scorer
Context: 1 Mb centred on the variant (the package default). Condition: blood, CD14-positive
monocytes (UBERON:0000178_CL:0001054), the example in the package's own README; blood because
the RNA tests in the answer key were done on blood cells.

Usage: python score_alphagenome.py            (score everything)
       python score_alphagenome.py --dry-run  (build the variant list only; no key, no network)
       python score_alphagenome.py --variants FILE --out FILE --log FILE   (another variant list, same columns)
"""
import csv, re, subprocess, sys, time, traceback
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
VARIANTS = ROOT / "data" / "splice_compare" / "variants_vcf_style.csv"
OUT = ROOT / "data" / "splice_compare" / "alphagenome.csv"
LOG = ROOT / "data" / "splice_compare" / "alphagenome_log.txt"
CONDITION = "UBERON:0000178_CL:0001054"
GENE = "NF1"


def say(msg):
    print(msg, flush=True)
    with open(LOG, "a") as f:
        f.write(msg + "\n")


def read_key():
    """Find the key file in external/ (.txt or .rtf) and return the key. Never printed."""
    ext = ROOT / "external"
    files = sorted(p for p in ext.iterdir() if p.is_file() and p.suffix.lower() in (".txt", ".rtf")
                   and re.search(r"api|key|mind|genome", p.name, re.I))
    if not files:
        raise SystemExit("No key file found in the external folder (looked for .txt or .rtf with 'key' or 'API' in the name).")
    p = files[0]
    if p.suffix.lower() == ".rtf":
        text = subprocess.run(["textutil", "-convert", "txt", "-stdout", str(p)],
                              capture_output=True, text=True, check=True).stdout
    else:
        text = p.read_text(errors="ignore")
    m = re.search(r"AIza[0-9A-Za-z_\-]{30,}", text)
    tokens = text.split()
    key = m.group(0) if m else (max(tokens, key=len) if tokens else "")
    if len(key) < 20:
        raise SystemExit(f"The key file {p.name} does not seem to hold a key (nothing long enough found).")
    say(f"key read from {p.name} (not shown)")
    return key


def load_variants():
    with open(VARIANTS, newline="") as f:
        rows = list(csv.DictReader(f))
    return [r for r in rows if r["pos"]], [r for r in rows if not r["pos"]]


def best(df, output_word):
    """Largest absolute raw score for NF1 rows whose output type or scorer mentions output_word."""
    if df is None or len(df) == 0:
        return ""
    sel = df
    if "gene_name" in sel.columns:
        sel = sel[sel["gene_name"] == GENE]
    col = "output_type" if "output_type" in sel.columns else "variant_scorer"
    sel = sel[sel[col].astype(str).str.upper().str.contains(output_word)]
    if col == "output_type" and output_word == "SPLICE_SITES":
        sel = sel[~sel[col].astype(str).str.upper().str.contains("USAGE")]
    if len(sel) == 0:
        return ""
    return round(float(sel["raw_score"].abs().max()), 4)


def main():
    global VARIANTS, OUT, LOG
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--variants"); ap.add_argument("--out"); ap.add_argument("--log")
    a = ap.parse_args()
    VARIANTS = Path(a.variants).resolve() if a.variants else VARIANTS
    OUT = Path(a.out).resolve() if a.out else OUT
    LOG = Path(a.log).resolve() if a.log else LOG
    dry = a.dry_run
    ok, skipped = load_variants()
    say(f"--- {time.strftime('%Y-%m-%d %H:%M:%S')} AlphaGenome run; {len(ok)} variants to score, {len(skipped)} without a position")

    from alphagenome.data import genome
    from alphagenome.models.v2 import dna_client, variant_scorers as vs

    scorers = [vs.RECOMMENDED_VARIANT_SCORERS[k] for k in ("SPLICE_SITES", "SPLICE_SITE_USAGE", "SPLICE_JUNCTIONS")]
    variants = [genome.Variant(chromosome=r["chrom"], position=int(r["pos"]),
                               reference_bases=r["ref"], alternate_bases=r["alt"]) for r in ok]
    intervals = [v.reference_interval.resize(dna_client.SEQUENCE_LENGTH_1MB) for v in variants]
    say(f"built {len(variants)} variants and intervals; scorers: {[str(s) for s in scorers]}")
    if dry:
        say("dry run: stopping before the key and the network")
        return

    model = dna_client.create(read_key())
    results = {}

    # first one alone, so a setup problem shows at once
    try:
        s = model.score_variant(interval=intervals[0], variant=variants[0], condition=CONDITION, variant_scorers=scorers)
        results[0] = vs.tidy_scores(s)
        say("first variant scored; columns: " + ", ".join(map(str, results[0].columns)))
    except Exception as e:
        say("the first variant failed: " + repr(e)[:600])
        raise

    batch = 25
    for start in range(1, len(variants), batch):
        idx = list(range(start, min(start + batch, len(variants))))
        try:
            out = model.score_variants(intervals=[intervals[i] for i in idx], variants=[variants[i] for i in idx],
                                       conditions=[CONDITION] * len(idx), variant_scorers=scorers,
                                       progress_bar=False, max_workers=4)
            for i, s in zip(idx, out):
                results[i] = vs.tidy_scores(s)
        except Exception as e:
            say(f"batch at {start} failed ({repr(e)[:200]}); scoring one at a time")
            for i in idx:
                try:
                    s = model.score_variant(interval=intervals[i], variant=variants[i], condition=CONDITION, variant_scorers=scorers)
                    results[i] = vs.tidy_scores(s)
                except Exception as e2:
                    results[i] = None
                    say(f"  {ok[i]['variant']}: failed ({repr(e2)[:200]})")
        say(f"scored {len(results)} of {len(variants)}")

    with open(OUT, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["variant", "ag_splice_sites", "ag_site_usage", "ag_junctions", "note"])
        for i, r in enumerate(ok):
            df = results.get(i)
            w.writerow([r["variant"], best(df, "SPLICE_SITES"), best(df, "SPLICE_SITE_USAGE"),
                        best(df, "JUNCTION"), "" if df is not None else "failed"])
        for r in skipped:
            w.writerow([r["variant"], "", "", "", r["note"] or "no position"])
    say(f"done: wrote {OUT.name}")


if __name__ == "__main__":
    try:
        main()
    except SystemExit:
        raise
    except Exception:
        say(traceback.format_exc()[-1500:])
        sys.exit(1)
