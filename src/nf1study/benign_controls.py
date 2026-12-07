"""Benign-control test: how often do the tools raise a false alarm on variants that are benign?

Needs open internet (run once on the Mac):   python -m nf1study.benign_controls
The definitions, thresholds and read-outs are fixed in REPORT_BENIGN_CONTROLS.md before any result.

Two kinds of control, per gene (NF1 and SPRED1):
  common          single-letter variants with gnomAD allele frequency >= 1e-3, ten times the tool's
                  own frequency limit. The full rule set calls all of these benign BY RULE, so they can
                  only test the tools-only class (AlphaMissense and SpliceAI before the frequency gate).
  clinvar_benign  variants ClinVar lists as benign or likely benign for exactly this allele, with no
                  other classification for that allele. The lookup service does not give ClinVar's
                  review status, so "two submitters, no conflict" cannot be applied from here.
                  Those rarer than 1e-4 form the subset that does not lean on frequency in the tool.

Steps: exon coordinates -> every known single-letter variant in coding exons and 20 bases either side
-> a light screening lookup (frequency and ClinVar only, not saved) -> the survivors get the normal,
saved lookup through vep_client.fetch -> classes -> tables and a summary.

Service addresses used (Ensembl REST). The first two could not be checked against the documentation
from the build workspace, so main() verifies the shape of each answer and stops with a clear message
if it differs:
  GET  /lookup/id/<transcript>?expand=1                    exons and coding start/end
  GET  /overlap/region/human/<region>?feature=variation    known variants with their alleles
  POST /vep/human/hgvs                                     the lookup the rest of the project uses
"""
import csv
import json
import sys
import time
from pathlib import Path

from . import classify, vep_client
from .analyze_stage2 import exact_ci

ROOT = Path(__file__).resolve().parents[2]
PANEL = ROOT / "data" / "panel"
COMMON_AF = 1e-3
FLANK = 20
BENIGN_TERMS = {"benign", "likely_benign"}
GENES = {
    # coords_tx: transcript whose exons define the search windows; clin/mane: transcripts flatten() reads
    "NF1": {"coords_tx": vep_client.MANE_TX, "clin": vep_client.CLIN_TX, "mane": vep_client.MANE_TX,
            "cache": ROOT / "data" / "cache" / "vep", "gap_domain": True},
    "SPRED1": {"coords_tx": "ENST00000299084", "clin": "ENST00000299084", "mane": "ENST00000299084",
               "cache": ROOT / "data" / "cache" / "vep_spred1", "gap_domain": False},
}


class ShapeError(RuntimeError):
    """The service answered in a form this code was not written for."""


# ------------------------------------------------------------------ pure steps (tested without internet)
def coding_windows(tx, flank=FLANK):
    """Transcript lookup (expand=1) -> (chromosome, [(start, end)]) covering coding exons +/- flank, merged."""
    try:
        chrom, exons = str(tx["seq_region_name"]), tx["Exon"]
        cds_lo, cds_hi = sorted((tx["Translation"]["start"], tx["Translation"]["end"]))
    except (KeyError, TypeError) as e:
        raise ShapeError(f"transcript lookup lacks {e}: expected seq_region_name, Exon[], Translation.start/end")
    spans = []
    for ex in exons:
        lo, hi = max(int(ex["start"]), cds_lo), min(int(ex["end"]), cds_hi)
        if lo <= hi:
            spans.append((lo - flank, hi + flank))
    spans.sort()
    merged = []
    for lo, hi in spans:
        if merged and lo <= merged[-1][1] + 1:
            merged[-1] = (merged[-1][0], max(merged[-1][1], hi))
        else:
            merged.append((lo, hi))
    return chrom, merged


def snv_names(chrom, features):
    """Overlap features -> sorted genomic names like '17:g.31169939T>A', one per alternative allele.

    Only single-letter changes on the forward strand are kept; the count of skipped features is returned too.
    """
    names, skipped = set(), 0
    for f in features:
        try:
            alleles, start, end = f["alleles"], int(f["start"]), int(f["end"])
        except (KeyError, TypeError, ValueError) as e:
            raise ShapeError(f"variant feature lacks {e}: expected alleles[], start, end")
        if start != end or f.get("strand", 1) != 1 or len(alleles) < 2 or any(a not in ("A", "C", "G", "T") for a in alleles):
            skipped += 1
            continue
        ref = alleles[0]
        names.update(f"{chrom}:g.{start}{ref}>{alt}" for alt in alleles[1:] if alt != ref)
    return sorted(names), skipped


def screen(record):
    """One lookup answer -> (highest gnomAD frequency of this allele or None, ClinVar terms for this allele)."""
    alt = (record.get("allele_string") or "/").split("/")[-1]
    af, terms = None, set()
    for c in record.get("colocated_variants", []):
        fr = (c.get("frequencies") or {}).get(alt) or {}
        for k in ("gnomade", "gnomadg"):
            if k in fr:
                af = max(af or 0, fr[k])
        for item in (c.get("clin_sig_allele") or "").split(";"):
            allele, _, value = item.partition(":")
            if allele == alt and value:
                terms.update(value.split("/"))
    return af, terms


def control_sources(af, terms):
    """Which control groups a variant belongs to (possibly both, possibly none)."""
    out = []
    if af is not None and af >= COMMON_AF:
        out.append("common")
    if terms and terms <= BENIGN_TERMS:
        out.append("clinvar_benign")
    return out


def flatten_for(gene, record):
    cfg = GENES[gene]
    old = (vep_client.CLIN_TX, vep_client.MANE_TX)
    vep_client.CLIN_TX, vep_client.MANE_TX = cfg["clin"], cfg["mane"]     # reuse the tested parser
    try:
        flat = vep_client.flatten(record)
    finally:
        vep_client.CLIN_TX, vep_client.MANE_TX = old
    if not cfg["gap_domain"]:
        flat["in_rasgap_domain"] = 0
    return flat


def kind_of(cons):
    if cons & classify.CANONICAL_TERMS:
        return "canonical_site"
    for term, kind in (("missense_variant", "missense"), ("stop_gained", "nonsense"), ("synonymous_variant", "synonymous"),
                       ("intron_variant", "intronic")):
        if term in cons:
            return kind
    return "other"


def read_out(gene, name, record, sources, af, terms):
    """One control -> the row written to the table."""
    flat = flatten_for(gene, record)
    tools_cls, flags = classify.classify_tools_only(flat)
    final = classify.classify(flat)
    cons = classify.terms(flat)
    ds, am = classify.max_splice_delta(flat), classify._f(flat.get("am_score"))
    edge = "exon_edge_position" in flags
    canonical = bool(cons & classify.CANONICAL_TERMS)
    return {
        "gene": gene, "name": name, "sources": "|".join(sources), "gnomad_af": "" if af is None else af,
        "rarer_than_gate": int(af is None or af <= classify.MAX_CREDIBLE_AF), "clinvar_this_allele": "|".join(sorted(terms)),
        "hgvs_c": flat["hgvs_c_clin"], "hgvs_p": flat["hgvs_p_clin"], "consequence": flat["consequence"], "kind": kind_of(cons),
        "am_score": "" if am is None else am, "spliceai_max": "" if ds is None else ds, "exon_edge": int(edge),
        "class_tools_only": tools_cls, "class_final": final["class_final"],
        "alarm_tools_only": int(classify.CATEGORY[tools_cls].startswith("PATHOGENIC")),
        "alarm_final": int(classify.CATEGORY[final["class_final"]].startswith("PATHOGENIC")),
        "alarm_missense_am": "" if kind_of(cons) != "missense" or am is None else int(am >= classify.AM_PATHOGENIC),
        "alarm_splice_05": "" if ds is None or canonical else int(ds >= classify.SPLICEAI_HIGH),
        "alarm_splice_edge_rule": "" if ds is None or canonical else int(ds >= classify.SPLICEAI_HIGH or (edge and ds >= classify.SPLICEAI_LOW)),
        "alarm_splice_02": "" if ds is None or canonical else int(ds >= classify.SPLICEAI_LOW),
    }


def _rate(rows, key):
    vals = [r[key] for r in rows if r[key] != ""]
    k, n = sum(vals), len(vals)
    return {"false_alarms": k, "n": n, "rate": round(k / n, 4) if n else None, "ci95": exact_ci(k, n)}


def summarize(rows):
    """Counts per gene and control source. The primary read-outs are marked in REPORT_BENIGN_CONTROLS.md."""
    out = {}
    for gene in sorted({r["gene"] for r in rows}):
        out[gene] = {}
        groups = {"common": lambda r: "common" in r["sources"].split("|"),
                  "clinvar_benign": lambda r: "clinvar_benign" in r["sources"].split("|"),
                  "clinvar_benign_rarer_than_gate": lambda r: "clinvar_benign" in r["sources"].split("|") and r["rarer_than_gate"]}
        for label, keep in groups.items():
            sel = [r for r in rows if r["gene"] == gene and keep(r)]
            by_kind = {}
            for r in sel:
                by_kind[r["kind"]] = by_kind.get(r["kind"], 0) + 1
            by_class = {}
            for r in sel:
                if r["alarm_tools_only"]:
                    by_class[r["class_tools_only"]] = by_class.get(r["class_tools_only"], 0) + 1
            out[gene][label] = {
                "n": len(sel), "by_kind": by_kind,
                "missense_alphamissense_0.564": _rate(sel, "alarm_missense_am"),
                "splicing_spliceai_0.5": _rate(sel, "alarm_splice_05"),
                "splicing_exon_edge_rule": _rate(sel, "alarm_splice_edge_rule"),
                "splicing_spliceai_0.2": _rate(sel, "alarm_splice_02"),
                "any_alarm_tools_only": _rate(sel, "alarm_tools_only"), "tools_only_alarm_classes": by_class,
                "any_alarm_after_frequency_gate": _rate(sel, "alarm_final"),
            }
    return out


# ------------------------------------------------------------------ steps that talk to the service
def _get_json(url):
    import requests
    for attempt in range(4):
        r = requests.get(url, headers={"Accept": "application/json"}, timeout=120)
        if r.status_code == 200:
            return r.json()
        time.sleep(5 * (attempt + 1))
    raise RuntimeError(f"no answer from {url} (HTTP {r.status_code}): {r.text[:200]}")


def _post_screen(names):
    """Light lookup without the prediction add-ons. Returns a list of records, or None if the batch is refused."""
    import requests
    for attempt in range(4):
        r = requests.post(f"{vep_client.SERVER}/vep/human/hgvs", json={"hgvs_notations": names},
                          headers={"Content-Type": "application/json", "Accept": "application/json"}, timeout=180)
        if r.status_code == 200:
            return r.json()
        if r.status_code == 400:
            return None
        time.sleep(5 * (attempt + 1))
    return None


def screen_all(names, post=_post_screen, batch=200, pause=0.3, log=print):
    """names -> {name: (frequency, ClinVar terms)} for every name the service answers. A refused batch is halved."""
    out, queue, done = {}, [names[i:i + batch] for i in range(0, len(names), batch)], 0
    while queue:
        chunk = queue.pop(0)
        records = post(chunk)
        if records is None:
            if len(chunk) > 1:
                mid = len(chunk) // 2
                queue[:0] = [chunk[:mid], chunk[mid:]]
            continue
        for rec in records:
            if isinstance(rec, dict) and rec.get("input") in chunk:
                out[rec["input"]] = screen(rec)
        done += len(chunk)
        if done % 2000 < len(chunk):
            log(f"   screened {done} of {len(names)}")
        time.sleep(pause)
    return out


def run_gene(gene, get_json=_get_json, post=_post_screen, fetch=None, log=print):
    cfg = GENES[gene]
    fetch = fetch or (lambda names: vep_client.fetch(names, cfg["cache"]))
    tx = get_json(f"{vep_client.SERVER}/lookup/id/{cfg['coords_tx']}?expand=1;content-type=application/json")
    chrom, windows = coding_windows(tx)
    log(f"{gene}: {len(windows)} windows, {sum(hi - lo + 1 for lo, hi in windows)} bases")
    names, skipped = set(), 0
    for lo, hi in windows:
        feats = get_json(f"{vep_client.SERVER}/overlap/region/human/{chrom}:{lo}-{hi}?feature=variation;content-type=application/json")
        if not isinstance(feats, list):
            raise ShapeError("variant overlap did not return a list")
        got, sk = snv_names(chrom, feats)
        names.update(got); skipped += sk
    names = sorted(names)
    log(f"{gene}: {len(names)} single-letter alleles to screen ({skipped} other features skipped)")
    seen = screen_all(names, post, log=log)
    picked = {n: (af, terms, control_sources(af, terms)) for n, (af, terms) in seen.items()}
    picked = {n: v for n, v in picked.items() if v[2]}
    log(f"{gene}: {len(seen)} answered, {len(picked)} controls; fetching full lookups")
    full = fetch(sorted(picked))
    rows = []
    for n in sorted(picked):
        rec = full.get(n, {"error": "missing"})
        if "error" in rec:
            continue
        af, terms, sources = picked[n]
        rows.append(read_out(gene, n, rec, sources, af, terms))
    return rows, {"alleles_screened": len(names), "answered": len(seen), "controls": len(rows), "features_skipped": skipped}


def main(genes=("NF1", "SPRED1")):
    PANEL.mkdir(parents=True, exist_ok=True)
    all_rows, counts = [], {}
    for gene in genes:
        try:
            rows, counts[gene] = run_gene(gene)
        except ShapeError as e:
            print(f"STOPPED: the Ensembl service answered in an unexpected form for {gene}: {e}")
            return 1
        if rows:
            with open(PANEL / f"benign_controls_{gene}.csv", "w", newline="") as f:
                w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
        all_rows += rows
    summary = {"definitions": {"common_af": COMMON_AF, "flank_bases": FLANK, "frequency_gate": classify.MAX_CREDIBLE_AF,
                               "alphamissense": classify.AM_PATHOGENIC, "spliceai": [classify.SPLICEAI_HIGH, classify.SPLICEAI_LOW]},
               "counts": counts, "results": summarize(all_rows)}
    (PANEL / "benign_controls_summary.json").write_text(json.dumps(summary, indent=1))
    print(json.dumps(summary, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
