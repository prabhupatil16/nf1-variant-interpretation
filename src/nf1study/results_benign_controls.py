"""Benign-control results: every count recomputed from the rows, then written up.

Run from the project folder (no internet needed):   python -m nf1study.results_benign_controls

The Mac run (benign_controls.py) wrote two tables and a summary. This module
  1. recomputes every read-out of REPORT_BENIGN_CONTROLS.md from the raw columns of the two tables
     (consequence, AlphaMissense score, SpliceAI score, frequency, ClinVar entry), not from the
     ready-made alarm columns,
  2. compares the result with the summary the run wrote,
  3. lists every false alarm by name, with where it sits relative to the exon edge,
  4. where the stored lookup answers are on this machine, adds which splice-site change SpliceAI
     predicts and whether that site is the exon's own,
  5. writes RESULTS_BENIGN_CONTROLS.md, data/panel/benign_controls_alarms.csv and
     data/panel/benign_controls_recount.json.

Nothing here changes a threshold or a rule. The plan and its definitions are in REPORT_BENIGN_CONTROLS.md.
"""
import csv
import hashlib
import json
import math
import re
import sys
from pathlib import Path

from . import benign_controls as bc
from . import classify

ROOT = Path(__file__).resolve().parents[2]
PANEL = ROOT / "data" / "panel"
OUT_MD = ROOT / "RESULTS_BENIGN_CONTROLS.md"
OUT_ALARMS = PANEL / "benign_controls_alarms.csv"
OUT_JSON = PANEL / "benign_controls_recount.json"
GENE_ORDER = ("NF1", "SPRED1")
GROUPS = ("common", "clinvar_benign", "clinvar_benign_rarer_than_gate")
GROUP_PLAIN = {"common": "common (frequency 1 in 1,000 or more)",
               "clinvar_benign": "ClinVar benign or likely benign",
               "clinvar_benign_rarer_than_gate": "ClinVar benign, rarer than the tool's frequency gate"}
RATE_KEYS = ("missense_alphamissense_0.564", "splicing_spliceai_0.5", "splicing_exon_edge_rule",
             "splicing_spliceai_0.2", "any_alarm_tools_only", "any_alarm_after_frequency_gate")
ALARM_COLUMNS = ["gene", "name", "hgvs_c", "hgvs_p", "groups", "gnomad_af", "clinvar_this_allele", "kind",
                 "consequence", "position_type", "position_note", "am_score", "spliceai_max", "alarms",
                 "class_tools_only", "class_final", "removed_by_frequency_gate",
                 "spliceai_event", "spliceai_event_site", "event_at_exons_own_site"]


# ------------------------------------------------------------------ reading
def table_path(gene):
    return PANEL / f"benign_controls_{gene}.csv"


def load(gene):
    with open(table_path(gene), newline="") as f:
        return list(csv.DictReader(f))


def fingerprint(paths):
    """One short code for the exact bytes of the input files: shows which data a results file was made from."""
    h = hashlib.sha256()
    for p in sorted(Path(p) for p in paths):
        h.update(p.name.encode())
        h.update(p.read_bytes())
    return h.hexdigest()[:16]


def input_files():
    return [table_path(g) for g in GENE_ORDER] + [PANEL / "benign_controls_summary.json"]


# ------------------------------------------------------------------ one row, from its raw columns
def _num(x):
    return None if x in ("", None) else float(x)


def derive(row):
    """Everything the read-outs need, worked out again from the raw columns of one control row."""
    cons = {t for t in row["consequence"].split("&") if t}
    canonical = bool(cons & classify.CANONICAL_TERMS)
    if canonical:
        kind = "canonical_site"
    elif "missense_variant" in cons:
        kind = "missense"
    elif "stop_gained" in cons:
        kind = "nonsense"
    elif "synonymous_variant" in cons:
        kind = "synonymous"
    elif "intron_variant" in cons:
        kind = "intronic"
    else:
        kind = "other"
    am, ds, af = _num(row["am_score"]), _num(row["spliceai_max"]), _num(row["gnomad_af"])
    edge = bool(cons & classify.SPLICE_REGION_TERMS) and not canonical
    groups = row["sources"].split("|")
    rarer = af is None or af <= classify.MAX_CREDIBLE_AF
    # the class the written rules give to these raw values (domain split left aside: not in this table)
    pseudo = {"consequence": row["consequence"], "am_score": row["am_score"], "ds_ag": row["spliceai_max"]}
    tools_cls, _ = classify.classify_tools_only(pseudo)
    tools_cls = tools_cls.replace("_NONGRD", "").replace("_GRD", "")
    final_cls = "BENIGN_BY_FREQUENCY" if (af is not None and af > classify.MAX_CREDIBLE_AF) else tools_cls
    return {
        "kind": kind, "canonical": canonical, "exon_edge": edge, "groups": groups, "rarer_than_gate": rarer,
        "am": am, "ds": ds, "af": af,
        "alarm_missense_am": None if kind != "missense" or am is None else am >= classify.AM_PATHOGENIC,
        "alarm_splice_05": None if ds is None or canonical else ds >= classify.SPLICEAI_HIGH,
        "alarm_splice_edge_rule": None if ds is None or canonical else
        (ds >= classify.SPLICEAI_HIGH or (edge and ds >= classify.SPLICEAI_LOW)),
        "alarm_splice_02": None if ds is None or canonical else ds >= classify.SPLICEAI_LOW,
        "class_tools_rederived": tools_cls, "class_final_rederived": final_cls,
        "alarm_tools_only": classify.CATEGORY[row["class_tools_only"]].startswith("PATHOGENIC"),
        "alarm_final": classify.CATEGORY[row["class_final"]].startswith("PATHOGENIC"),
    }


def row_checks(rows):
    """Does every ready-made column of the table agree with what its raw columns give? Returns the disagreements."""
    bad = []

    def flag(x):                      # None/True/False -> '' / '1' / '0', the way the table stores it
        return "" if x is None else str(int(x))

    for r in rows:
        d = derive(r)
        pairs = [("kind", d["kind"], r["kind"]), ("exon_edge", flag(d["exon_edge"]), r["exon_edge"]),
                 ("rarer_than_gate", flag(d["rarer_than_gate"]), r["rarer_than_gate"]),
                 ("alarm_missense_am", flag(d["alarm_missense_am"]), r["alarm_missense_am"]),
                 ("alarm_splice_05", flag(d["alarm_splice_05"]), r["alarm_splice_05"]),
                 ("alarm_splice_edge_rule", flag(d["alarm_splice_edge_rule"]), r["alarm_splice_edge_rule"]),
                 ("alarm_splice_02", flag(d["alarm_splice_02"]), r["alarm_splice_02"]),
                 ("alarm_tools_only", flag(d["alarm_tools_only"]), r["alarm_tools_only"]),
                 ("alarm_final", flag(d["alarm_final"]), r["alarm_final"]),
                 ("class_tools_only", d["class_tools_rederived"],
                  r["class_tools_only"].replace("_NONGRD", "").replace("_GRD", "")),
                 ("class_final", d["class_final_rederived"],
                  r["class_final"].replace("_NONGRD", "").replace("_GRD", ""))]
        bad += [(r["gene"], r["name"], what, f"raw columns give {new!r}, table says {old!r}")
                for what, new, old in pairs if new != old]
    return bad


# ------------------------------------------------------------------ the read-outs
def exact_interval(k, n, alpha=0.05):
    """Exact (Clopper-Pearson) interval for k of n, not rounded. Written out again here, on purpose not shared
    with the run's own function, so that the two can be checked against each other.

    lower bound p: chance of k or more = alpha/2;  upper bound p: chance of k or fewer = alpha/2.
    """
    if n == 0:
        return (None, None)

    def at_most(x, p):
        return sum(math.comb(n, i) * p ** i * (1 - p) ** (n - i) for i in range(x + 1))

    def solve(too_low):
        lo, hi = 0.0, 1.0
        for _ in range(80):
            mid = (lo + hi) / 2
            if too_low(mid):
                lo = mid
            else:
                hi = mid
        return (lo + hi) / 2

    low = 0.0 if k == 0 else solve(lambda p: 1 - at_most(k - 1, p) < alpha / 2)
    high = 1.0 if k == n else solve(lambda p: at_most(k, p) > alpha / 2)
    return (low, high)


def _rate(values):
    vals = [v for v in values if v is not None]
    k, n = sum(vals), len(vals)
    lo, hi = exact_interval(k, n)
    return {"false_alarms": k, "n": n, "rate": round(k / n, 4) if n else None,
            "ci95": [None if lo is None else round(lo, 6), None if hi is None else round(hi, 6)]}


def in_group(d, group):
    if group == "common":
        return "common" in d["groups"]
    if group == "clinvar_benign":
        return "clinvar_benign" in d["groups"]
    return "clinvar_benign" in d["groups"] and d["rarer_than_gate"]


def recount(rows):
    """The same shape as the 'results' part of benign_controls_summary.json, from the raw columns."""
    out = {}
    for gene in sorted({r["gene"] for r in rows}):
        out[gene] = {}
        pairs = [(r, derive(r)) for r in rows if r["gene"] == gene]
        for group in GROUPS:
            sel = [(r, d) for r, d in pairs if in_group(d, group)]
            by_kind, by_class = {}, {}
            for r, d in sel:
                by_kind[d["kind"]] = by_kind.get(d["kind"], 0) + 1
                if d["alarm_tools_only"]:
                    by_class[r["class_tools_only"]] = by_class.get(r["class_tools_only"], 0) + 1
            out[gene][group] = {
                "n": len(sel), "by_kind": by_kind,
                "missense_alphamissense_0.564": _rate(d["alarm_missense_am"] for _, d in sel),
                "splicing_spliceai_0.5": _rate(d["alarm_splice_05"] for _, d in sel),
                "splicing_exon_edge_rule": _rate(d["alarm_splice_edge_rule"] for _, d in sel),
                "splicing_spliceai_0.2": _rate(d["alarm_splice_02"] for _, d in sel),
                "any_alarm_tools_only": _rate(d["alarm_tools_only"] for _, d in sel),
                "tools_only_alarm_classes": by_class,
                "any_alarm_after_frequency_gate": _rate(d["alarm_final"] for _, d in sel),
            }
    return out


def by_position(rows):
    """Post hoc, descriptive (not a read-out of the plan): the splicing alarms of the ClinVar-benign controls,
    split into exon-edge positions and all other positions. The exon-edge rule only changes calls at the former."""
    out = {}
    for gene in sorted({r["gene"] for r in rows}):
        out[gene] = {}
        sel = [d for d in (derive(r) for r in rows if r["gene"] == gene)
               if "clinvar_benign" in d["groups"] and d["alarm_splice_05"] is not None]
        for label, keep in (("exon_edge_positions", lambda d: d["exon_edge"]), ("other_positions", lambda d: not d["exon_edge"])):
            part = [d for d in sel if keep(d)]
            out[gene][label] = {"n": len(part), "spliceai_0.5": _rate(d["alarm_splice_05"] for d in part),
                                "spliceai_0.2": _rate(d["alarm_splice_02"] for d in part)}
    return out


def compare_with_summary(mine, summary_results):
    """List every place where the recount and the run's own summary differ (empty list = they agree)."""
    diffs = []
    for gene in sorted(set(mine) | set(summary_results)):
        for group in GROUPS:
            a, b = mine.get(gene, {}).get(group), summary_results.get(gene, {}).get(group)
            if a is None or b is None:
                diffs.append((gene, group, "missing on one side")); continue
            for key in ("n", "by_kind", "tools_only_alarm_classes"):
                if a[key] != b[key]:
                    diffs.append((gene, group, f"{key}: recount {a[key]} vs summary {b[key]}"))
            for key in RATE_KEYS:
                for part in ("false_alarms", "n", "rate"):
                    if a[key][part] != b[key][part]:
                        diffs.append((gene, group, f"{key}.{part}: recount {a[key][part]} vs summary {b[key][part]}"))
                ca, cb = a[key]["ci95"], list(b[key]["ci95"])
                if [None if x is None else round(x, 3) for x in ca] != [None if x is None else round(x, 3) for x in cb]:
                    diffs.append((gene, group, f"{key}.ci95: recount {ca} vs summary {cb}"))
    return diffs


# ------------------------------------------------------------------ where a variant sits
_INTRON = re.compile(r"^c\.(\d+)([+-])(\d+)[ACGT]>[ACGT]$")
_EXON = re.compile(r"^c\.(\d+)[ACGT]>[ACGT]$")


def exon_bounds(rows):
    """Last base (donor side) and first base (acceptor side) of exons, read from the intron names in the table."""
    donors, acceptors = set(), set()
    for r in rows:
        m = _INTRON.match(r["hgvs_c"])
        if m:
            (donors if m.group(2) == "+" else acceptors).add(int(m.group(1)))
    return donors, acceptors


def locate(hgvs_c, donors, acceptors):
    """'c.1260+13G>A' -> ('intron', 1260, 13);  'c.42C>A' -> ('exon', 42, first base or None, last base or None)."""
    m = _INTRON.match(hgvs_c)
    if m:
        return ("intron", int(m.group(1)), int(m.group(3)) * (1 if m.group(2) == "+" else -1))
    m = _EXON.match(hgvs_c)
    if not m:
        return None
    p = int(m.group(1))
    first = max((a for a in acceptors if a <= p), default=None)
    last = min((d for d in donors if d >= p), default=None)
    # a boundary on the far side of the neighbouring exon is not this exon's edge
    if first is not None and any(first <= d < p for d in donors):
        first = None
    if last is not None and any(p < a <= last for a in acceptors):
        last = None
    return ("exon", p, first, last)


def position_note(hgvs_c, donors, acceptors):
    """Plain words: how far from the exon edge."""
    loc = locate(hgvs_c, donors, acceptors)
    if loc is None:
        return ""
    if loc[0] == "intron":
        off = loc[2]
        return f"intron, {abs(off)} bases {'after the exon end' if off > 0 else 'before the exon start'}"
    _, p, first, last = loc
    parts = []
    if first is not None:
        parts.append(f"base {p - first + 1} of its exon")
    if last is not None:
        gap = last - p
        parts.append("the exon's last base" if gap == 0 else f"{gap} base{'' if gap == 1 else 's'} before the exon's last base")
    return "exon, " + ("; ".join(parts) if parts else "edges not known from this table")


def position_type(d):
    if d["canonical"]:
        return "canonical splice site"
    where = "intron" if d["kind"] == "intronic" else ("exon" if d["kind"] in ("missense", "synonymous", "nonsense") else "other")
    return f"{where}, exon-edge position" if d["exon_edge"] else f"{where}, not at an exon edge"


# ------------------------------------------------------------------ what SpliceAI predicts (needs the stored answers)
EVENT_PLAIN = {"AG": "new acceptor site", "AL": "acceptor site lost", "DG": "new donor site", "DL": "donor site lost"}


def spliceai_event(gene, name, hgvs_c, donors, acceptors, cache_dir=None):
    """Which of the four SpliceAI read-outs is the highest, where the predicted site lies, and whether that
    site is the exon's own. Returns ('', '', '') when the stored answer is not on this machine.

    Position rule, checked against the canonical-site variants in the stored answers (see the test file):
    the predicted donor position is the exon's last base, the predicted acceptor position its first base.
    """
    cfg = bc.GENES[gene]
    f = bc.vep_client._cache_file(Path(cache_dir or cfg["cache"]), name)
    if not f.exists():
        return "", "", ""
    rec = json.loads(f.read_text())
    sp = None
    for t in rec.get("transcript_consequences", []):
        if t.get("transcript_id", "").split(".")[0] == cfg["clin"] and t.get("spliceai"):
            sp = t["spliceai"]
    loc = locate(hgvs_c, donors, acceptors)
    if not sp or loc is None:
        return "", "", ""
    best = max(float(sp.get(f"DS_{k}", 0) or 0) for k in EVENT_PLAIN)
    kinds = [k for k in EVENT_PLAIN if float(sp.get(f"DS_{k}", 0) or 0) == best]
    events, sites, own = [], [], []
    for k in kinds:
        dp = int(sp.get(f"DP_{k}", 0))
        site, is_own = _site(loc, dp, k, donors, acceptors)
        events.append(f"{EVENT_PLAIN[k]} ({best:g})"); sites.append(site); own.append("yes" if is_own else "no")
    return " / ".join(events), " / ".join(sites), " / ".join(own)


def _site(loc, dp, kind, donors, acceptors):
    """Variant position plus SpliceAI's offset -> (c. name of the predicted site, is it the exon's own site?)."""
    want = acceptors if kind[0] == "A" else donors
    if loc[0] == "intron":
        anchor, off = loc[1], loc[2] + dp
        if off == 0 or (loc[2] > 0) != (off > 0):      # the offset walks back into the exon
            pos = anchor + off
            return f"c.{pos}", pos in want
        return f"c.{anchor}{'+' if off > 0 else '-'}{abs(off)}", False
    _, p, first, last = loc
    q = p + dp
    if last is not None and q > last:
        return f"c.{last}+{q - last}", False
    if first is not None and q < first:
        return f"c.{first}-{first - q}", False
    return f"c.{q}", q in want


# ------------------------------------------------------------------ the false alarms, by name
def alarm_rows(rows, with_events=True):
    """Every control that trips any read-out, with the read-outs it trips."""
    out = []
    for gene in GENE_ORDER:
        mine = [r for r in rows if r["gene"] == gene]
        donors, acceptors = exon_bounds(mine)
        for r in mine:
            d = derive(r)
            trips = [label for label, key in (("missense_0.564", "alarm_missense_am"), ("splice_0.5", "alarm_splice_05"),
                                              ("splice_exon_edge_rule", "alarm_splice_edge_rule"), ("splice_0.2", "alarm_splice_02"),
                                              ("tools_class", "alarm_tools_only"), ("after_frequency_gate", "alarm_final"))
                     if d[key]]
            if not trips:
                continue
            ev = spliceai_event(gene, r["name"], r["hgvs_c"], donors, acceptors) if (with_events and d["alarm_splice_02"]) else ("", "", "")
            out.append({
                "gene": gene, "name": r["name"], "hgvs_c": r["hgvs_c"], "hgvs_p": r["hgvs_p"], "groups": r["sources"],
                "gnomad_af": r["gnomad_af"], "clinvar_this_allele": r["clinvar_this_allele"], "kind": d["kind"],
                "consequence": r["consequence"], "position_type": position_type(d),
                "position_note": position_note(r["hgvs_c"], donors, acceptors),
                "am_score": r["am_score"], "spliceai_max": r["spliceai_max"], "alarms": ";".join(trips),
                "class_tools_only": r["class_tools_only"], "class_final": r["class_final"],
                "removed_by_frequency_gate": int(d["alarm_tools_only"] and not d["alarm_final"]),
                "spliceai_event": ev[0], "spliceai_event_site": ev[1], "event_at_exons_own_site": ev[2],
            })
    return out


def stored_answer_check(gene, rows):
    """Rebuild every row from the stored lookup answer and compare all columns. None if the answers are absent."""
    cfg = bc.GENES[gene]
    cache = Path(cfg["cache"])
    if not cache.exists():
        return None
    checked, differ, missing = 0, [], 0
    for r in rows:
        f = bc.vep_client._cache_file(cache, r["name"])
        if not f.exists():
            missing += 1; continue
        rec = json.loads(f.read_text())
        af, terms = bc.screen(rec)
        if bc.control_sources(af, terms) != r["sources"].split("|"):
            differ.append((r["name"], "sources", "|".join(bc.control_sources(af, terms)), r["sources"]))
        new = bc.read_out(gene, r["name"], rec, r["sources"].split("|"), af, terms)
        checked += 1
        for k, v in new.items():
            a, b = str(v), r[k]
            if a != b:
                try:
                    if abs(float(a) - float(b)) < 1e-12:
                        continue
                except ValueError:
                    pass
                differ.append((r["name"], k, a, b))
    return {"checked": checked, "missing": missing, "differ": differ}


# ------------------------------------------------------------------ the write-up
def _pct(x):
    """Share in percent: one decimal, two below 10% so that rare alarms are not rounded away."""
    if x is None:
        return "n/a"
    return f"{100 * x:.2f}%" if 0 < x < 0.1 else f"{100 * x:.1f}%"


def _cell(rate):
    if not rate["n"]:
        return "none to test"
    lo, hi = rate["ci95"]
    return f"{rate['false_alarms']} of {rate['n']:,} ({_pct(rate['rate'])}; {_pct(lo)} to {_pct(hi)})"


def _af(x):
    if x == "":
        return "not in gnomAD"
    v = float(x)
    return "0" if v == 0 else (f"{v:.2g}" if v < 0.001 else f"{v:.4f}".rstrip("0"))


def _table(header, lines):
    return ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)] + ["| " + " | ".join(str(c) for c in ln) + " |" for ln in lines]


def build(rows=None, summary=None):
    """Everything the write-up needs, as one dictionary (also saved as json)."""
    rows = rows if rows is not None else [r for g in GENE_ORDER for r in load(g)]
    summary = summary if summary is not None else json.loads((PANEL / "benign_controls_summary.json").read_text())
    mine = recount(rows)
    return {
        "inputs_fingerprint": fingerprint(input_files()),
        "definitions": summary["definitions"], "counts": summary["counts"],
        "recount": mine,
        "differences_from_run_summary": compare_with_summary(mine, summary["results"]),
        "row_disagreements": row_checks(rows),
        "label_counts": {g: _label_counts([r for r in rows if r["gene"] == g]) for g in GENE_ORDER},
        "post_hoc_by_position": by_position(rows),
    }


def _label_counts(rows):
    cb = [r for r in rows if "clinvar_benign" in r["sources"].split("|")]
    return {"clinvar_benign": len(cb),
            "likely_benign_only": sum(r["clinvar_this_allele"] == "likely_benign" for r in cb),
            "benign_only": sum(r["clinvar_this_allele"] == "benign" for r in cb),
            "both": sum(r["clinvar_this_allele"] == "benign|likely_benign" for r in cb),
            "not_in_gnomad": sum(r["gnomad_af"] == "" for r in cb),
            "common_only": sum(r["sources"] == "common" for r in rows),
            "common_and_clinvar_benign": sum(r["sources"] == "common|clinvar_benign" for r in rows)}


def markdown(result, alarms, stored, rows):
    R, L = result["recount"], []
    add = L.append
    add("# Benign-control test: results")
    add("")
    add("Plan: REPORT_BENIGN_CONTROLS.md, fixed before the run. The run itself needs internet and was done on the Mac")
    add("(`run_benign_controls.command`). This file is written by `python -m nf1study.results_benign_controls`, which")
    add("recomputes every number below from the two result tables. No number here was typed by hand, and no")
    add("threshold or rule was changed.")
    add("")
    add("## What was run")
    add("")
    c = result["counts"]
    add(_tbl_counts(c, result["label_counts"]))
    add("")
    add("Known variants at these positions that are not single-letter changes were left out ("
        + ", ".join(f"{g}: {c[g]['features_skipped']:,}" for g in GENE_ORDER) + ").")
    add("")
    add("A control is a known single-letter variant in a coding exon or within 20 bases of one that is either")
    add("common in gnomAD (1 in 1,000 or more) or listed in ClinVar as benign or likely benign for exactly that")
    add("letter change and nothing else.")
    add("")
    add("## Check of the run's summary against its rows")
    add("")
    nd, nr = len(result["differences_from_run_summary"]), len(result["row_disagreements"])
    add(f"- Recount from the raw columns against `benign_controls_summary.json`: "
        f"{'every count, share and interval agrees' if not nd else str(nd) + ' differences (listed in benign_controls_recount.json)'}.")
    add(f"- Ready-made alarm and class columns against the raw columns of the same row: "
        f"{'all agree' if not nr else str(nr) + ' disagreements (listed in benign_controls_recount.json)'}.")
    for gene in GENE_ORDER:
        s = stored.get(gene)
        if s is None:
            add(f"- {gene}: rows could not be rebuilt from the stored lookup answers (not on this machine).")
        else:
            add(f"- {gene}: {s['checked']:,} rows rebuilt from the stored lookup answers; "
                f"{'all columns identical' if not s['differ'] else str(len(s['differ'])) + ' cells differ'}"
                f"{'' if not s['missing'] else '; ' + str(s['missing']) + ' answers missing'}.")
    add("")
    add("## Primary read-outs (tools only, before the frequency gate)")
    add("")
    add("False alarms of all controls tested, with the share and its exact 95% interval in brackets.")
    add("")
    lines = []
    for gene in GENE_ORDER:
        for group in GROUPS:
            g = R[gene][group]
            lines.append((gene, GROUP_PLAIN[group], f"{g['n']:,}", _cell(g["missense_alphamissense_0.564"]),
                          _cell(g["splicing_spliceai_0.5"]), _cell(g["splicing_exon_edge_rule"])))
    L += _table(("Gene", "Control group", "Controls", "1. Missense: AlphaMissense 0.564 or above",
                 "2. SpliceAI 0.5 or above (canonical sites set aside)", "3. Exon-edge rule (0.5, or 0.2 at an exon edge)"), lines)
    add("")
    add("## Secondary read-outs")
    add("")
    lines = []
    for gene in GENE_ORDER:
        for group in GROUPS:
            g = R[gene][group]
            classes = ", ".join(f"{k} {v}" for k, v in sorted(g["tools_only_alarm_classes"].items())) or "none"
            lines.append((gene, GROUP_PLAIN[group], _cell(g["splicing_spliceai_0.2"]), _cell(g["any_alarm_tools_only"]),
                          classes, _cell(g["any_alarm_after_frequency_gate"])))
    L += _table(("Gene", "Control group", "SpliceAI 0.2 or above everywhere", "Any damaging class, tools alone",
                 "Which classes", "Any damaging class after the frequency gate"), lines)
    add("")
    lines = []
    for gene in GENE_ORDER:
        for group in GROUPS:
            k = R[gene][group]["by_kind"]
            lines.append((gene, GROUP_PLAIN[group]) + tuple(k.get(x, 0) for x in ("missense", "synonymous", "intronic", "nonsense", "canonical_site", "other")))
    L += _table(("Gene", "Control group", "Missense", "Synonymous", "Intronic", "Nonsense", "Canonical site", "Other"), lines)
    add("")
    add("The full rule set gives 0 false alarms on the common group by construction (the gate calls anything above")
    add("1 in 10,000 benign), so that zero proves nothing; the plan says so in advance.")
    add("")
    add("### Post hoc, descriptive (not in the plan): the splicing alarms split by position")
    add("")
    add("ClinVar-benign controls only. The exon-edge rule lowers the cut from 0.5 to 0.2 at exon-edge positions and nowhere")
    add("else, so its cost in false alarms is the difference between the two columns in the exon-edge rows.")
    add("")
    lines = []
    for gene in GENE_ORDER:
        for label, plain in (("exon_edge_positions", "exon-edge positions"), ("other_positions", "all other positions")):
            g = result["post_hoc_by_position"][gene][label]
            lines.append((gene, plain, f"{g['n']:,}", _cell(g["spliceai_0.5"]), _cell(g["spliceai_0.2"])))
    L += _table(("Gene", "Position", "Controls", "SpliceAI 0.5 or above", "SpliceAI 0.2 or above"), lines)
    add("")

    # ---- alarms by name
    def pick(gene, test):
        return [a for a in alarms if a["gene"] == gene and test(a)]

    def has(a, label):
        return label in a["alarms"].split(";")

    add("## False alarms by name")
    add("")
    add("Frequency is the higher of the gnomAD exome and genome values for that letter change. \"ClinVar\" is the")
    add("entry for that exact letter change. Names are on the classic transcript (NM_000267.3; SPRED1: NM_152594.3).")
    for gene in GENE_ORDER:
        add("")
        ms = pick(gene, lambda a: has(a, "missense_0.564"))
        add(f"### {gene}: missense controls with AlphaMissense 0.564 or above: {_how_many(ms)}")
        add("")
        if ms:
            L += _table(("DNA change", "Protein", "AlphaMissense", "SpliceAI", "Where", "Frequency", "ClinVar", "Group", "Final class"),
                        [(a["hgvs_c"], a["hgvs_p"], a["am_score"], a["spliceai_max"], _where(a), _af(a["gnomad_af"]),
                          a["clinvar_this_allele"].replace("|", ", ") or "no entry", a["groups"].replace("|", " + "), a["class_final"]) for a in ms])
        s5 = pick(gene, lambda a: has(a, "splice_0.5"))
        add("")
        add(f"### {gene}: SpliceAI 0.5 or above (canonical sites set aside): {_how_many(s5)}")
        add("")
        if s5:
            L += _splice_table(s5)
        se = pick(gene, lambda a: has(a, "splice_exon_edge_rule") and not has(a, "splice_0.5"))
        add("")
        add(f"### {gene}: added by the exon-edge rule (0.2 to 0.5 at an exon-edge position): {_how_many(se)}")
        add("")
        if se:
            L += _splice_table(se)
        s2 = pick(gene, lambda a: has(a, "splice_0.2") and not has(a, "splice_exon_edge_rule"))
        add("")
        add(f"### {gene}: added by a flat 0.2 (0.2 to 0.5, not at an exon edge): {_how_many(s2)}")
        add("")
        if s2:
            L += _splice_table(s2)
    add("")

    # ---- the 18, summed up
    add("## The NF1 splicing alarms at 0.5, summed up")
    add("")
    s5 = [a for a in alarms if a["gene"] == "NF1" and has(a, "splice_0.5") and "clinvar_benign" in a["groups"].split("|")]
    by_kind = {}
    for a in s5:
        by_kind[a["kind"]] = by_kind.get(a["kind"], 0) + 1
    edge = sum("exon-edge position" in a["position_type"] for a in s5)
    add(f"- {len(s5)} ClinVar-benign controls: " + ", ".join(f"{v} {k}" for k, v in sorted(by_kind.items(), key=lambda kv: -kv[1])) + ".")
    add(f"- {edge} sit at an exon-edge position (as the lookup service labels it); {len(s5) - edge} do not.")
    intr = sorted((a for a in s5 if a["kind"] == "intronic"), key=lambda a: a["name"])
    add("- Intronic ones, distance from the exon: " + ", ".join(f"{a['hgvs_c']}" for a in intr) + ".")
    exo = sorted((a for a in s5 if a["kind"] != "intronic"), key=lambda a: a["name"])
    add("- Exonic ones: " + "; ".join(f"{a['hgvs_c']} ({a['position_note'].replace('exon, ', '')})" for a in exo) + ".")
    own = [a for a in s5 if a["event_at_exons_own_site"]]
    if own:
        n_own = sum("yes" in a["event_at_exons_own_site"] for a in own)
        add(f"- What SpliceAI predicts (from the stored answers, {len(own)} of {len(s5)} available): in {n_own} the predicted change is at")
        add(f"  the exon's own splice site; in {len(own) - n_own} it is a site somewhere else (a new site, or the loss of a site that is")
        add("  not the exon's own boundary).")
        by_site = {}
        for a in own:
            by_site.setdefault(a["spliceai_event_site"], []).append(a)
        shared = [f"{len(v)} at {k}" for k, v in sorted(by_site.items(), key=lambda kv: (-len(kv[1]), kv[0])) if len(v) > 1]
        add(f"- The {len(own)} alarms come down to {len(by_site)} distinct predicted sites"
            + (": " + ", ".join(shared) + ", the rest one each." if shared else "."))
    clusters = _clusters(s5)
    if clusters:
        add("- Clusters: " + "; ".join(clusters) + ".")
    add("")

    # ---- gate
    add("## What the frequency gate removes")
    add("")
    for gene in GENE_ORDER:
        gone = [a for a in alarms if a["gene"] == gene and a["removed_by_frequency_gate"]]
        if not gone:
            add(f"- {gene}: nothing. No control with a damaging class by the tools is above 1 in 10,000.")
            continue
        for group in ("clinvar_benign", "common"):
            sub = [a for a in gone if group in a["groups"].split("|")]
            before, after = R[gene][group]["any_alarm_tools_only"]["false_alarms"], R[gene][group]["any_alarm_after_frequency_gate"]["false_alarms"]
            add(f"- {gene}, {GROUP_PLAIN[group]}: {before} damaging calls by the tools alone, {after} after the gate. Removed: "
                + ("; ".join(f"{a['hgvs_c']} ({a['class_tools_only']}, frequency {_af(a['gnomad_af'])})" for a in sub) or "none") + ".")
    add("- In the group rarer than the gate the gate cannot act, so tools-only and final counts are the same there.")
    add("")

    # ---- oddities
    odd = _oddities(rows, alarms, R)
    add("## Things that look odd")
    add("")
    for line in odd:
        add("- " + line)
    add("")
    add("## How to read these numbers: the circularity, stated plainly")
    add("")
    add("From the plan, unchanged:")
    add("- The common group is ten times above the tool's own frequency gate. Its zero after the gate is by")
    add("  construction. Only the tools-only columns say anything for that group.")
    add("- ClinVar benign labels lean on frequency themselves. The group rarer than the gate is the only one where")
    add("  neither the label's cut-off nor the tool's gate does the work.")
    add("- \"Two submitters, no conflict\" could not be applied: the lookup service gives no review status. The")
    lc = result["label_counts"]["NF1"]
    add(f"  stand-in is \"benign or likely benign only, for this exact letter change\". In NF1, {lc['likely_benign_only']:,} of the")
    add(f"  {lc['clinvar_benign']:,} ClinVar controls carry \"likely benign\" alone, so most rest on a weak label.")
    add("")
    add("Added by the main session for this write-up (general points, not re-read from a source tonight):")
    add("- AlphaMissense and ClinVar are not independent. The score's cut-offs were tuned against ClinVar labels,")
    add("  and laboratories that submit to ClinVar use such scores. Agreement between the two is partly built in.")
    add("- ClinVar \"benign\" calls for intronic and synonymous variants partly rest on splice predictors and on the")
    add("  absence of evidence, not on RNA studies. A control that is labelled benign and still scores high on")
    add("  SpliceAI is therefore either a false alarm of the tool or a wrong label; this test cannot tell which.")
    add("  The same dependence makes the splicing false-alarm rates here more likely too low than too high.")
    add("")
    add("## Limits")
    add("")
    add("- Single-letter changes only; no deletions, insertions or deep-intronic variants (20 bases either side of exons).")
    add("- Few missense controls: the missense intervals are wide, above all for SPRED1.")
    add("- For SPRED1 the 1 in 10,000 gate is the NF1 value, not one derived for Legius syndrome, and there is no domain split.")
    add("- Benign controls give the false-alarm side only. Sensitivity comes from the patient RNA sets, not from here.")
    add("- This file lists SpliceAI and AlphaMissense scores for individual variants; check the licence terms before")
    add("  it goes into a public repository.")
    add("")
    add(f"Inputs fingerprint: `{result['inputs_fingerprint']}` (the two result tables and the run's summary).")
    add("Full list of alarms: `data/panel/benign_controls_alarms.csv`. Recount: `data/panel/benign_controls_recount.json`.")
    return "\n".join(L) + "\n"


def _how_many(alarm_list):
    n = len(alarm_list)
    if not n:
        return "none"
    cb = sum("clinvar_benign" in a["groups"].split("|") for a in alarm_list)
    co = sum(a["groups"] == "common" for a in alarm_list)
    return f"{n} ({cb} in the ClinVar-benign group" + (f", {co} common only" if co else "") + ")"


def _where(a):
    return a["position_note"] + ("; exon-edge position" if "exon-edge position" in a["position_type"] else "")


def _af2(x):
    return "none" if x is None else _af(str(x))


def exome_genome_af(gene, name, cache_dir=None):
    """(gnomAD exome frequency, gnomAD genome frequency) of this letter change from the stored answer, or None."""
    cfg = bc.GENES[gene]
    f = bc.vep_client._cache_file(Path(cache_dir or cfg["cache"]), name)
    if not f.exists():
        return None
    rec = json.loads(f.read_text())
    alt = (rec.get("allele_string") or "/").split("/")[-1]
    ex = ge = None
    for c in rec.get("colocated_variants", []):
        fr = (c.get("frequencies") or {}).get(alt) or {}
        if "gnomade" in fr:
            ex = max(ex or 0, fr["gnomade"])
        if "gnomadg" in fr:
            ge = max(ge or 0, fr["gnomadg"])
    return ex, ge


def _tbl_counts(c, labels):
    lines = []
    for gene in GENE_ORDER:
        lb = labels[gene]
        lines.append((gene, f"{c[gene]['alleles_screened']:,}", f"{c[gene]['answered']:,}", f"{c[gene]['controls']:,}",
                      f"{lb['clinvar_benign']:,}", f"{lb['common_only'] + lb['common_and_clinvar_benign']:,}",
                      f"{lb['common_and_clinvar_benign']:,}", f"{lb['not_in_gnomad']:,}"))
    return "\n".join(_table(("Gene", "Letter changes screened", "Answered", "Controls", "ClinVar benign group",
                             "Common group", "In both groups", "ClinVar controls absent from gnomAD"), lines))


def _splice_table(rows):
    head = ("DNA change", "Protein", "SpliceAI", "Where", "Frequency", "ClinVar", "Group", "What SpliceAI predicts", "Predicted site", "Exon's own site?")
    return _table(head, [(a["hgvs_c"], a["hgvs_p"] or "none", a["spliceai_max"], _where(a),
                          _af(a["gnomad_af"]), a["clinvar_this_allele"].replace("|", ", ") or "no entry", a["groups"].replace("|", " + "),
                          a["spliceai_event"] or "not on this machine", a["spliceai_event_site"] or "", a["event_at_exons_own_site"] or "") for a in rows])


def _gpos(name):
    return int(re.search(r"g\.(\d+)", name).group(1))


def _runs(items, gap=5):
    """Sort (position, item) pairs and split them into runs whose neighbours are at most `gap` bases apart."""
    runs, cur = [], []
    for p, a in sorted(items, key=lambda x: (x[0], x[1]["name"])):
        if cur and p - cur[-1][0] > gap:
            runs.append(cur); cur = []
        cur.append((p, a))
    if cur:
        runs.append(cur)
    return runs


def _clusters(alarm_list):
    """Alarms at neighbouring genomic positions (within 5 bases of the next one), in plain words."""
    out = []
    for g in _runs([(_gpos(a["name"]), a) for a in alarm_list]):
        if len(g) >= 3:
            out.append(f"{len(g)} of the alarms lie within {g[-1][0] - g[0][0] + 1} bases of each other "
                       f"({g[0][1]['hgvs_c']} to {g[-1][1]['hgvs_c']})")
    return out


def _oddities(rows, alarms, R):
    out = []
    for gene in GENE_ORDER:
        mine = [r for r in rows if r["gene"] == gene]
        # 1. a canonical splice-site change among the controls
        for r in mine:
            d = derive(r)
            if d["canonical"]:
                out.append(f"A canonical splice-site change is among the {gene} controls ({r['sources'].replace('|', ' + ')} group): {r['hgvs_c']}, "
                           f"gnomAD frequency {_af(r['gnomad_af'])}, ClinVar entry for this letter change "
                           f"\"{r['clinvar_this_allele'].replace('|', ', ') or 'none'}\". The tools call it {r['class_tools_only']} "
                           f"(SpliceAI {r['spliceai_max']}); the frequency gate turns it into {r['class_final']}. So \"common\" does not "
                           f"guarantee benign, and here the gate overrules a canonical change that ClinVar lists as disease-causing.")
        # 2. many controls above the frequency gate packed into a few bases
        above = [(_gpos(r["name"]), r) for r in mine if not derive(r)["rarer_than_gate"]]
        for g in _runs(above):
            if len(g) >= 4:
                n_alarm = sum(derive(r)["alarm_tools_only"] for _, r in g)
                def both(r):
                    eg = exome_genome_af(gene, r["name"])
                    return f"{r['hgvs_c']} at {_af(r['gnomad_af'])}" + ("" if eg is None else f" (exomes {_af2(eg[0])}, genomes {_af2(eg[1])})")
                out.append(f"{len(g)} {gene} controls with a frequency above the gate lie within {g[-1][0] - g[0][0] + 1} bases of each other: "
                           + ", ".join(both(r) for _, r in g)
                           + f". {n_alarm} of them are called damaging by the tools alone. Out of {len(above)} such controls in the whole gene, "
                             "this many in one spot, next to a splice site, in a gene where such changes cause disease, is hard to believe: "
                             "a technical artefact in the frequency data at this spot is a likely explanation "
                             "(where the exome figure is many times the genome figure, that points the same way; one possible "
                             "cause, not checked, is sequence from the partial copies of NF1 elsewhere in the genome being placed here). "
                             "Not verified.")
        # 3. common controls whose ClinVar entry is not purely benign
        mixed = [r for r in mine if "common" in r["sources"].split("|") and "clinvar_benign" not in r["sources"].split("|")]
        if mixed:
            out.append(f"{len(mixed)} of the {gene} common controls {'is' if len(mixed) == 1 else 'are'} not in the ClinVar-benign group, because ClinVar has no entry or a mixed one: "
                       + "; ".join(f"{r['hgvs_c']} ({r['clinvar_this_allele'].replace('|', ', ') or 'no entry'})" for r in mixed) + ".")
    # 4. several splicing alarms explained by one predicted event
    s5 = [a for a in alarms if "splice_0.5" in a["alarms"].split(";")]
    for g in _runs([(_gpos(a["name"]), a) for a in s5]):
        if len(g) >= 3:
            sites = sorted({a["spliceai_event_site"] for _, a in g if a["spliceai_event_site"]})
            events = sorted({a["spliceai_event"].split(" (")[0] for _, a in g if a["spliceai_event"]})
            own = {a["event_at_exons_own_site"] for _, a in g if a["event_at_exons_own_site"]}
            lo = min(float(a["spliceai_max"]) for _, a in g)
            out.append(f"{len(g)} of the {g[0][1]['gene']} splicing alarms at 0.5 are at neighbouring positions ({g[0][1]['hgvs_c']} to {g[-1][1]['hgvs_c']}), "
                       f"all scoring {lo:g} or more. "
                       + (f"SpliceAI predicts the same thing for each: {', '.join(events)} at {', '.join(sites)}"
                          + (", which is not the exon's own splice site. " if own == {"no"} else ". ") if sites else "")
                       + "One feature of the model, not several independent errors, accounts for these. Whether that site is used in normal RNA was not checked.")
    # 5. alarms that sit just above a cut
    for a in alarms:
        if a["am_score"] and "missense_0.564" in a["alarms"].split(";") and float(a["am_score"]) < classify.AM_PATHOGENIC + 0.05:
            out.append(f"{a['gene']} {a['hgvs_c']} ({a['hgvs_p']}) scores {a['am_score']} on AlphaMissense, just above the 0.564 cut: a borderline alarm.")
    for gene in GENE_ORDER:
        s = R[gene]["clinvar_benign"]["splicing_spliceai_0.5"]
        if s["n"] and not s["false_alarms"]:
            out.append(f"{gene}: no splicing alarm at 0.5 among {s['n']} ClinVar-benign controls, but with so few the true rate could still be as high as {_pct(s['ci95'][1])}.")
    return out


def main():
    rows = [r for g in GENE_ORDER for r in load(g)]
    result = build(rows)
    alarms = alarm_rows(rows)
    stored = {g: stored_answer_check(g, [r for r in rows if r["gene"] == g]) for g in GENE_ORDER}
    result["stored_answer_check"] = {g: (None if s is None else {"checked": s["checked"], "missing": s["missing"], "cells_that_differ": len(s["differ"])})
                                     for g, s in stored.items()}
    with open(OUT_ALARMS, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=ALARM_COLUMNS); w.writeheader(); w.writerows(alarms)
    OUT_JSON.write_text(json.dumps(result, indent=1))
    OUT_MD.write_text(markdown(result, alarms, stored, rows))
    print(f"wrote {OUT_MD.name}, {OUT_ALARMS.name} ({len(alarms)} alarm rows), {OUT_JSON.name}")
    print("differences from the run's summary:", len(result["differences_from_run_summary"]),
          "| row disagreements:", len(result["row_disagreements"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
