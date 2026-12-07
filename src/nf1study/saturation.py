"""Score everything in advance: every possible single-letter change in a gene's coding exons and
the bases next to them, looked up once and stored.

Needs open internet, so the lookups run on the Mac:   python -m nf1study.saturation   (run_saturation.command)
   --gene NF1       NF1 and SPRED1 are configured; another gene is resolved at run time (see gene_config)
   --flank 20       bases either side of each coding exon (20 is the window of the benign-control test)
   --limit 200      a trial: that many changes, spread evenly over the gene, plus the single-letter changes of
                    the known-answer panel. A later full run does not repeat them
   --plan-only      count the changes and estimate the time, then stop (needs internet for the coordinates)
   --table-only     rebuild the table and the summary from the answers already stored (no internet)
   --fresh          refuse to continue an earlier run (no stored answer is ever deleted; move the folder away first)
   --retry-refused  ask again for the names the service refused or skipped in an earlier run
   --out DIR        where everything is written (default data/saturation)

What is reused, so that the numbers are the same numbers as everywhere else in the project:
   exon windows       benign_controls.coding_windows on Ensembl's transcript lookup (ran on the Mac 2026-12-06)
   the lookup         the request vep_client.fetch sends (vep_client.OPTIONS: AlphaMissense, SpliceAI, gnomAD, ClinVar)
   reading an answer  vep_client.flatten, through the same transcript switch benign_controls and spred1_panel use
   class and codes    classify.classify and evidence.evidence_codes. No rule or threshold lives in this file.

What is new: the list of names (three alternatives for every base), storage of the raw answers in
compressed batches instead of one file per name, continuing after an interruption, and the table.

One request that gets no answer never stops the run by itself (the bulk scoring of 2026-12-06 was held
up for ten minutes, and then stopped, by single names). After a failed request a name that was answered
before is asked again: if that fails too the service is down and the run stops cleanly, to be continued
by starting it again; if it works, the failed request is cut in half until the name at fault stands
alone, and that name becomes a row that says so. See lookup().

Nothing about the gene is typed here. Exon coordinates and reference letters are fetched from Ensembl
when the job runs and saved next to the answers (plan_flank<N>.json), then cross-checked against
alleles looked up earlier (the benign-control table) before any lookup is spent.

Service addresses (Ensembl REST). The second and the two marked "optional" could not be checked against
the documentation from the build workspace, so each answer's shape is verified and the run stops with a
clear message if it differs:
   GET  /lookup/id/<transcript>?expand=1             exons and coding start/end   (used on the Mac 2026-12-06)
   GET  /sequence/region/human/<chr>:<a>..<b>:1      reference letters of one window
   POST /vep/human/hgvs                              the lookup                   (used throughout the project)
   GET  /lookup/symbol/homo_sapiens/<symbol>?expand=1   optional: canonical transcript of a gene not configured
   GET  /info/data, /info/rest, /info/software          optional: which release answered (saved as received)

Files written under data/saturation/ (keep this folder out of the public repository: see NOTICE.txt):
   <GENE>/plan_flank<N>.json        coordinates and reference letters as fetched
   <GENE>/raw/batch_00001.json.gz   raw answers, about 100 per file
   <GENE>/progress.json             how far the run is (readable while it runs)
   saturation_console.txt           everything the job printed, every start added at the end (written by run_saturation.command)
   saturation_<GENE>.csv            one row per change, when every planned change has an answer
   saturation_<GENE>_partial.csv    the same while answers are still missing (a trial, an interrupted run)
   saturation_<GENE>_summary.json   counts by class, by rule and by evidence code; agreement with earlier lookups
   saturation_<GENE>_missense_matrix.csv   one row per residue and amino-acid swap, for a gene-wide map
"""
import collections
import csv
import datetime
import gzip
import json
import os
import socket
import sys
import time
import zlib
from pathlib import Path

from . import benign_controls, classify, spred1_panel, vep_client
from . import evidence_v02 as evidence   # frozen version 0.2 rules used for the stored saturation table
from .benign_controls import ShapeError

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "data" / "saturation"
PANEL = ROOT / "data" / "panel"
FLANK = benign_controls.FLANK        # 20 bases, the window already used for the benign controls
BATCH = 100                          # the request size vep_client.fetch uses
PAUSE = 0.5                          # seconds between requests, as in vep_client.fetch
BASES = "ACGT"
STALE_SECONDS = 20 * 60              # a run that gave no sign of life for this long is not in the way
REFUSED = "refused by the lookup service (HTTP 400)"
UNANSWERED = "the lookup service gave no answer for this name"
NO_ANSWER_IN_TIME = "the lookup service did not answer for this name (asked twice, while it answered for others)"
TIMEOUT, ATTEMPTS = 90, 3            # one ordinary request: a normal one took 5 to 16 seconds on 2026-12-06
QUICK_TIMEOUT, QUICK_ATTEMPTS = 60, 1   # while looking for the one name at fault
AM_GAP_LIMIT = 5                     # requests in a row with missense changes but no AlphaMissense score at all
MAX_FAILED_REQUESTS = 60             # in one run. Finding one name at fault among 100 takes about nine

# Measured on the user's Mac on 2026-12-06 from the file times and sizes of the stored answers of the
# benign-control run: 3,069 single-letter changes, full lookups, 31 requests of 100 between 05:59:18
# and 06:03:15 UTC (30 intervals in 237 s, 5 to 16 s each), and 36.7 MB of answers in all.
# The same answers, written the way this job stores them (100 to a compressed file), shrink about
# twelve-fold (72 to 95 KB per file), and one row of the table takes about 420 bytes. Used for estimates only.
SECONDS_PER_BATCH = 8.0
BYTES_PER_ANSWER = 12000
COMPRESSION = 12
BYTES_PER_TABLE_ROW = 420

GENES = {
    "NF1": {k: benign_controls.GENES["NF1"][k] for k in ("coords_tx", "clin", "mane", "gap_domain")},
    # one transcript, the one spred1_panel.py already uses
    "SPRED1": {"coords_tx": spred1_panel.TX, "clin": spred1_panel.TX, "mane": spred1_panel.TX, "gap_domain": False},
}
CARRIED_OVER = ("the rules were written for NF1: the frequency limit of 1e-4 and the wording of the evidence "
                "codes are NF1's, and the GAP-domain split of damaging missense is switched off")

BOOK = ["name", "gene", "transcript", "pos", "ref", "alt", "window", "in_coding_exon", "bases_from_exon"]
FLAT_KEYS = list(vep_client.flatten({}))          # whatever the project's parser returns, in its order
CALLS = ["spliceai_max", "kind", "class_tools_only", "class_final", "category", "splice_call", "flags",
         "call_missense_am", "call_splice_05", "call_splice_edge_rule_candidate", "call_splice_02",
         "evidence_codes", "points_min", "points_max", "stand_alone_benign", "lookup_error"]
COLUMNS = BOOK + FLAT_KEYS + CALLS
INT_KEYS = {"start", "end", "dp_ag", "dp_al", "dp_dg", "dp_dl", "in_rasgap_domain", "protein_pos_clin", "protein_pos_mane"}
FLOAT_KEYS = {"am_score", "ds_ag", "ds_al", "ds_dg", "ds_dl", "gnomad_exome_af", "gnomad_genome_af"}

NOTICE = """This folder holds answers of the Ensembl lookup service for every possible single-letter change.

Keep it out of the public repository unless redistribution has been cleared:
  - the answers and the tables contain SpliceAI scores. SpliceAI's precomputed scores are free for
    academic and not-for-profit use only;
  - they also contain AlphaMissense scores, whose licence terms must be checked before any public release.
Anyone can rebuild these files for themselves by running run_saturation.command.
"""


class ServiceDown(RuntimeError):
    """The lookup service did not give a usable answer after several tries. Progress is kept."""


class Busy(RuntimeError):
    """Another run of the same job is still working in this folder."""


def _now():
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d %H:%M:%S UTC")


def say(text):
    """print, pushed out at once: the console is copied to a file and must be readable while the job runs."""
    print(text, flush=True)


def _write_json(path, obj):
    tmp = Path(str(path) + ".part")
    tmp.write_text(json.dumps(obj, indent=1))
    os.replace(tmp, path)


# ------------------------------------------------------------------ gene configuration
def flatten_with(cfg, record):
    """vep_client.flatten read on this gene's transcripts (the switch benign_controls.flatten_for uses)."""
    old = (vep_client.CLIN_TX, vep_client.MANE_TX)
    vep_client.CLIN_TX, vep_client.MANE_TX = cfg["clin"], cfg["mane"]
    try:
        flat = vep_client.flatten(record)
    finally:
        vep_client.CLIN_TX, vep_client.MANE_TX = old
    if not cfg["gap_domain"]:
        flat["in_rasgap_domain"] = 0
    return flat


def canonical_transcript(symbol, get_json):
    """Ask Ensembl, at run time, which transcript is the canonical protein-coding one for a gene symbol."""
    gene = get_json(f"{vep_client.SERVER}/lookup/symbol/homo_sapiens/{symbol}?expand=1;content-type=application/json")
    try:
        picks = [t["id"] for t in gene["Transcript"] if t.get("is_canonical") == 1 and t.get("biotype") == "protein_coding"]
    except (KeyError, TypeError) as e:
        raise ShapeError(f"gene lookup for {symbol} lacks {e}: expected Transcript[] with id, is_canonical, biotype")
    if len(picks) != 1:
        raise ShapeError(f"expected one canonical protein-coding transcript for {symbol}, found {len(picks)}: "
                         f"name the transcript with --transcript")
    return picks[0]


def gene_config(gene, transcript=None, get_json=None):
    """NF1 and SPRED1 are configured. Any other gene uses one transcript: the one given, or the one
    Ensembl marks as canonical when the job runs. No transcript name is typed into this file."""
    if transcript:
        cfg = {"coords_tx": transcript, "clin": transcript, "mane": transcript, "gap_domain": False}
    elif gene in GENES:
        cfg = dict(GENES[gene])
    else:
        if get_json is None:
            raise ShapeError(f"{gene} is not configured: give its transcript with --transcript")
        tx = canonical_transcript(gene, get_json)
        cfg = {"coords_tx": tx, "clin": tx, "mane": tx, "gap_domain": False}
    cfg["gene"] = gene
    cfg["rules_note"] = "" if gene == "NF1" and not transcript else CARRIED_OVER
    return cfg


# ------------------------------------------------------------------ pure steps (tested without internet)
def coding_spans(tx):
    """The coding parts of the exons, without any flank: [(start, end)]."""
    return benign_controls.coding_windows(tx, flank=0)[1]


def check_sequence(answer, chrom, lo, hi):
    """One sequence answer -> the reference letters of chrom:lo-hi, or ShapeError."""
    if not isinstance(answer, dict) or not isinstance(answer.get("seq"), str):
        raise ShapeError("sequence answer lacks 'seq'")
    seq = answer["seq"].upper()
    if len(seq) != hi - lo + 1:
        raise ShapeError(f"sequence for {chrom}:{lo}-{hi} has {len(seq)} letters, expected {hi - lo + 1}")
    if set(seq) - set(BASES + "N"):
        raise ShapeError(f"sequence for {chrom}:{lo}-{hi} holds letters other than A, C, G, T, N")
    ident = str(answer.get("id") or "")
    if ident.endswith(":-1"):
        raise ShapeError(f"sequence answer is for the reverse strand ({ident})")
    return seq           # right place and right letters are proven by check_against_known and by the service itself


def _distance(pos, spans):
    if not spans:
        return ""
    return min(0 if lo <= pos <= hi else (lo - pos if pos < lo else pos - hi) for lo, hi in spans)


def plan(windows, reference, chrom, gene="NF1", transcript="", exons=None):
    """Every possible single-letter change in the windows, in genomic order.

    windows    [(start, end)] from benign_controls.coding_windows
    reference  {(start, end): letters} as fetched for each window (forward strand)
    exons      coding spans without flank, for the bookkeeping columns
    Each change is a dict: name (the genomic name the lookup service accepts, '17:g.31169939T>A'),
    gene, transcript, chrom, pos, ref, alt, window (1-based), in_coding_exon, bases_from_exon.
    The c. and p. names are not derived here: they come back with the answer.
    """
    spans = sorted(exons or [])
    out = []
    for i, (lo, hi) in enumerate(windows, 1):
        seq = (reference.get((lo, hi)) or "").upper()
        if len(seq) != hi - lo + 1:
            raise ShapeError(f"reference letters for window {lo}-{hi} are missing or of the wrong length")
        for off, ref in enumerate(seq):
            if ref not in BASES:
                continue                    # an unknown base in the reference: nothing to name
            pos = lo + off
            dist = _distance(pos, spans)
            for alt in BASES:
                if alt != ref:
                    out.append({"name": f"{chrom}:g.{pos}{ref}>{alt}", "gene": gene, "transcript": transcript,
                                "chrom": chrom, "pos": pos, "ref": ref, "alt": alt, "window": i,
                                "in_coding_exon": "" if dist == "" else int(dist == 0), "bases_from_exon": dist})
    return out


def spread(alleles, limit):
    """A trial sample: 'limit' changes spread evenly over the whole list (all of it if limit is larger)."""
    if not limit or limit >= len(alleles):
        return list(alleles)
    step = len(alleles) / limit
    return [alleles[int(i * step)] for i in range(limit)]


def panel_names(panel_dir=PANEL):
    """Genomic names of the single-letter changes in the known-answer panel (stored values of 2026-12-05).
    They are put into every trial, so that a trial also re-checks known answers through this job's own path."""
    f = Path(panel_dir) / "vep_lookups_2026-12-05.csv"
    if not f.exists():
        return []
    out = []
    for r in read_table(f):
        ref, _, alt = (r.get("alleles") or "").partition("/")
        if r.get("start") and r.get("start") == r.get("end") and len(ref) == 1 and len(alt) == 1 and ref in BASES and alt in BASES:
            out.append(f"{r.get('chrom')}:g.{r['start']}{ref}>{alt}")
    return out


def trial_sample(alleles, limit, must_include=()):
    """spread(), plus every planned change named in must_include; plan order, nothing twice."""
    if not limit or limit >= len(alleles):
        return list(alleles)
    keep = {a["name"] for a in spread(alleles, limit)} | set(must_include)
    return [a for a in alleles if a["name"] in keep]


def estimate(n_alleles, batch=BATCH, seconds_per_batch=SECONDS_PER_BATCH):
    """Rough cost of looking up n changes, from the pace and sizes measured on the Mac on 2026-12-06."""
    requests_needed = -(-n_alleles // batch)
    return {"alleles": n_alleles, "requests": requests_needed,
            "minutes": round(requests_needed * seconds_per_batch / 60, 1),
            "raw_answers_mb_before_compression": round(n_alleles * BYTES_PER_ANSWER / 1e6),
            "stored_answers_mb": round(n_alleles * BYTES_PER_ANSWER / COMPRESSION / 1e6),
            "table_mb": round(n_alleles * BYTES_PER_TABLE_ROW / 1e6)}


def check_against_known(alleles, known_names):
    """Reference letters of the plan against names looked up earlier. Returns (compared, [names that disagree])."""
    ref_at = {a["pos"]: a["ref"] for a in alleles}
    compared, bad = 0, []
    for n in known_names:
        try:
            chrom, rest = n.split(":g.")
            pos, ref = int(rest[:-3]), rest[-3]
        except (ValueError, IndexError):
            continue
        if alleles and chrom != alleles[0]["chrom"] or pos not in ref_at:
            continue
        compared += 1
        if ref_at[pos] != ref:
            bad.append(n)
    return compared, bad


# ------------------------------------------------------------------ storage: compressed batches, never one file per name
def batch_files(raw):
    return sorted(Path(raw).glob("batch_*.json.gz"))


def write_batch(raw, records, meta=None):
    """One request's answers -> the next batch file. Written under a temporary name first, so an
    interruption can never leave half a batch behind under a real name."""
    raw = Path(raw)
    raw.mkdir(parents=True, exist_ok=True)
    used = [int(f.name[6:11]) for f in raw.glob("batch_*") if f.name[6:11].isdigit()]
    path = raw / f"batch_{max(used, default=0) + 1:05d}.json.gz"
    tmp = Path(str(path) + ".part")
    with gzip.open(tmp, "wt", encoding="utf-8") as f:
        json.dump({"meta": meta or {}, "records": records}, f, separators=(",", ":"))
    os.replace(tmp, path)
    return path


def iter_answers(raw, log=None):
    """Every stored answer once, as (name, record). A file that cannot be read is named and skipped,
    so its changes are simply looked up again."""
    seen, refusals = set(), {}
    for f in batch_files(raw):
        try:
            with gzip.open(f, "rt", encoding="utf-8") as fh:
                payload = json.load(fh)
            records = payload["records"]
        except (OSError, EOFError, ValueError, KeyError, TypeError, zlib.error) as e:
            if log:
                log(f"   {f.name} cannot be read ({type(e).__name__}); its changes will be looked up again")
            continue
        for rec in records:
            name = rec.get("input") if isinstance(rec, dict) else None
            if not name or name in seen:
                continue
            if "error" in rec:
                refusals.setdefault(name, rec)      # kept back: a real answer for the same name wins
                continue
            seen.add(name)
            yield name, rec
    for name, rec in refusals.items():
        if name not in seen:
            yield name, rec


def stored_names(raw, log=None):
    """{name: True if a real answer is stored, False if only a refusal or a 'no answer' note is}."""
    return {name: "error" not in rec for name, rec in iter_answers(raw, log)}


def names_done(raw, log=None, retry_refused=False):
    """Names that need no further lookup. With retry_refused, names the service refused are asked again."""
    return {name for name, real in stored_names(raw, log).items() if real or not retry_refused}


# ------------------------------------------------------------------ reading answers into rows
def table_row(cfg, allele, record):
    """One change and its answer -> one row of the table. Class and codes come from the project's own functions."""
    row = {k: allele.get(k, "") for k in BOOK}
    row.update({k: "" for k in FLAT_KEYS + CALLS})
    if "error" in record:
        row["lookup_error"] = record["error"]
        return row
    flat = flatten_with(cfg, record)
    cls = classify.classify(flat)
    ev = evidence.evidence_codes(flat, cls)
    cons = classify.terms(flat)
    kind = benign_controls.kind_of(cons)
    ds, am = classify.max_splice_delta(flat), classify._f(flat.get("am_score"))
    edge = "exon_edge_position" in cls["flags"].split(";")
    canonical = bool(cons & classify.CANONICAL_TERMS)
    row.update({k: ("" if flat.get(k) is None else flat.get(k)) for k in FLAT_KEYS})
    row.update({
        "spliceai_max": "" if ds is None else ds, "kind": kind,
        "class_tools_only": cls["class_tools_only"], "class_final": cls["class_final"],
        "category": classify.CATEGORY[cls["class_final"]], "splice_call": cls["splice_call"], "flags": cls["flags"],
        # the same definitions as the read-outs of the benign-control test (benign_controls.read_out)
        "call_missense_am": "" if kind != "missense" or am is None else int(am >= classify.AM_PATHOGENIC),
        "call_splice_05": "" if ds is None or canonical else int(ds >= classify.SPLICEAI_HIGH),
        "call_splice_edge_rule_candidate": "" if ds is None or canonical else int(
            ds >= classify.SPLICEAI_HIGH or (edge and ds >= classify.SPLICEAI_LOW)),
        "call_splice_02": "" if ds is None or canonical else int(ds >= classify.SPLICEAI_LOW),
        "evidence_codes": ";".join(f"{c['code']}:{c['strength']}" for c in ev["codes"]),
        "points_min": ev["points_min"], "points_max": ev["points_max"],
        "stand_alone_benign": int(ev["stand_alone_benign"]),
    })
    if not (flat.get("hgvs_c_clin") or flat.get("hgvs_c_mane")):
        row["lookup_error"] = "the answer does not mention this gene's transcript"
    return row


def build_rows(cfg, alleles, raw, log=None):
    """All stored answers for the planned changes -> (rows in plan order, counts)."""
    wanted = {a["name"]: a for a in alleles}
    got = {}
    for name, rec in iter_answers(raw, log):
        if name in wanted:
            got[name] = table_row(cfg, wanted[name], rec)
    rows = [got[a["name"]] for a in alleles if a["name"] in got]
    counts = {"planned": len(alleles), "answered": len(rows),
              "missing": len(alleles) - len(rows), "lookup_errors": sum(1 for r in rows if r["lookup_error"])}
    return rows, counts


def write_table(path, rows, columns=COLUMNS):
    tmp = Path(str(path) + ".part")
    with open(tmp, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=columns)
        w.writeheader()
        w.writerows(rows)
    os.replace(tmp, path)


def read_table(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def as_flat(row):
    """A table row -> the flat lookup row the report and classify work on, so a stored change needs no lookup."""
    out = {}
    for k in FLAT_KEYS:
        v = row.get(k, "")
        try:
            out[k] = v if v == "" else int(v) if k in INT_KEYS else float(v) if k in FLOAT_KEYS else v
        except (TypeError, ValueError):
            out[k] = v
    return out


def index(rows):
    """Look-up tables for instant answers. A c. name means different changes in the two numberings from
    c.4111 on (NF1), so each numbering has its own table, as in vep_client.lookup_name."""
    out = {"genomic": {}, "clinical": {}, "mane": {}}
    for r in rows:
        if r.get("lookup_error"):
            continue
        out["genomic"][r["name"]] = r
        if r.get("hgvs_c_clin"):
            out["clinical"][r["hgvs_c_clin"]] = r
        if r.get("hgvs_c_mane"):
            out["mane"][r["hgvs_c_mane"]] = r
    return out


# ------------------------------------------------------------------ summary and map
def _count(rows, key):
    return dict(sorted(collections.Counter(r[key] for r in rows).items()))


def _called(rows, key):
    vals = [int(r[key]) for r in rows if r[key] != ""]
    return {"called": sum(vals), "n": len(vals)}


def missense_matrix(rows):
    """One line per residue and amino-acid swap reachable by a single-letter change: the data for a map.

    Several DNA changes can give the same swap; AlphaMissense scores the swap, SpliceAI the DNA change,
    so the highest SpliceAI score of the DNA changes is kept and their number is given.
    """
    cells = {}
    for r in rows:
        if r.get("lookup_error") or "missense_variant" not in r["consequence"].split("&") or "/" not in r["amino_acids"]:
            continue
        ref_aa, alt_aa = r["amino_acids"].split("/")[:2]
        key = (str(r["protein_pos_mane"]), str(r["protein_pos_clin"]), ref_aa, alt_aa)
        c = cells.setdefault(key, {"protein_pos_mane": r["protein_pos_mane"], "protein_pos_clin": r["protein_pos_clin"],
                                   "ref_aa": ref_aa, "alt_aa": alt_aa, "am_score": r["am_score"], "am_class": r["am_class"],
                                   "n_dna_changes": 0, "max_spliceai": "", "classes": set(), "dna_changes": [],
                                   "am_scores_differ": 0})
        c["n_dna_changes"] += 1
        c["dna_changes"].append(r["hgvs_c_clin"] or r["hgvs_c_mane"])
        c["classes"].add(r["class_final"])
        if str(r["am_score"]) != str(c["am_score"]):
            c["am_scores_differ"] = 1
        if r["spliceai_max"] != "" and (c["max_spliceai"] == "" or float(r["spliceai_max"]) > float(c["max_spliceai"])):
            c["max_spliceai"] = r["spliceai_max"]

    def order(c):
        return (int(c["protein_pos_mane"] or c["protein_pos_clin"] or 0), c["alt_aa"])
    out = []
    for c in sorted(cells.values(), key=order):
        out.append(dict(c, classes="|".join(sorted(c["classes"])), dna_changes="|".join(c["dna_changes"])))
    return out


MATRIX_COLUMNS = ["protein_pos_mane", "protein_pos_clin", "ref_aa", "alt_aa", "am_score", "am_class",
                  "n_dna_changes", "max_spliceai", "classes", "dna_changes", "am_scores_differ"]


def summarise(rows):
    """Counts by class and consequence, and how many possible changes each rule calls."""
    ok = [r for r in rows if not r.get("lookup_error")]
    mis = [r for r in ok if r["kind"] == "missense"]
    bands = collections.Counter()
    for r in mis:
        code, strength = evidence.alphamissense_strength(classify._f(r["am_score"]))
        bands["no code" if code is None else f"{code} {strength}"] += 1
    codes = collections.Counter(c for r in ok for c in r["evidence_codes"].split(";") if c)
    seen = [r for r in ok if classify.max_population_af(r) is not None]
    matrix = missense_matrix(ok)
    return {
        "changes": len(rows), "with_an_answer": len(ok), "lookup_errors": len(rows) - len(ok),
        "in_coding_exons": sum(1 for r in ok if str(r["in_coding_exon"]) == "1"),
        "by_kind": _count(ok, "kind"), "by_consequence": _count(ok, "consequence"),
        "by_class_tools_only": _count(ok, "class_tools_only"), "by_class_final": _count(ok, "class_final"),
        "by_category": _count(ok, "category"), "by_splice_call": _count(ok, "splice_call"),
        "rules": {
            "missense_alphamissense_0.564": _called(ok, "call_missense_am"),
            "missense_below_0.34": {"called": sum(1 for r in mis if r["am_score"] != "" and float(r["am_score"]) < classify.AM_BENIGN),
                                    "n": sum(1 for r in mis if r["am_score"] != "")},
            "missense_without_alphamissense_score": sum(1 for r in mis if r["am_score"] == ""),
            "missense_without_alphamissense_score_by_window": dict(sorted(collections.Counter(
                str(r["window"]) for r in mis if r["am_score"] == "").items(), key=lambda kv: (len(kv[0]), kv[0]))),
            "missense_clingen_bands": dict(sorted(bands.items())),
            "canonical_splice_sites": sum(1 for r in ok if r["kind"] == "canonical_site"),
            "splicing_spliceai_0.5": _called(ok, "call_splice_05"),
            "splicing_exon_edge_rule_candidate": _called(ok, "call_splice_edge_rule_candidate"),
            "splicing_spliceai_0.2": _called(ok, "call_splice_02"),
            "without_spliceai_score": sum(1 for r in ok if r["spliceai_max"] == ""),
            "seen_in_gnomad": len(seen),
            "above_frequency_gate": sum(1 for r in seen if classify.max_population_af(r) > classify.MAX_CREDIBLE_AF),
            "tool_called_damaging_but_too_common": sum(1 for r in ok if "tool_called_damaging_but_too_common" in r["flags"].split(";")),
            "with_a_clinvar_entry_for_this_allele": sum(1 for r in ok if r["clinvar_sig_this_allele"]),
        },
        "evidence_codes": dict(sorted(codes.items())),
        "missense_map": {"residues_with_a_missense_change": len({(m["protein_pos_mane"], m["protein_pos_clin"]) for m in matrix}),
                         "amino_acid_swaps": len(matrix),
                         "swaps_whose_dna_changes_disagree_on_alphamissense": sum(m["am_scores_differ"] for m in matrix)},
    }


def _same(a, b, tol=1e-3):
    try:
        return abs(float(a) - float(b)) <= tol
    except (TypeError, ValueError):
        return str(a if a is not None else "") == str(b if b is not None else "")


def compare_with_earlier(rows, gene, panel_dir=PANEL):
    """Do the stored changes agree with lookups made earlier through the project's normal path?

    benign_controls_<GENE>.csv   scores and tools-only class must be identical (the final class can move
                                 if gnomAD in the service is updated between the two runs, so it is counted apart)
    vep_lookups_2026-12-05.csv   the known-answer panel (NF1): scores and names must be identical
    Returns counts and the first differences; nothing is changed.
    """
    by_name = {r["name"]: r for r in rows if not r.get("lookup_error")}
    out = {}
    f = Path(panel_dir) / f"benign_controls_{gene}.csv"
    if f.exists():
        n, diff, final_diff = 0, [], 0
        for old in read_table(f):
            new = by_name.get(old["name"])
            if not new:
                continue
            n += 1
            for a, b in (("hgvs_c", "hgvs_c_clin"), ("am_score", "am_score"), ("spliceai_max", "spliceai_max"),
                         ("class_tools_only", "class_tools_only")):
                if not _same(old[a], new[b]):
                    diff.append([old["name"], a, old[a], new[b]])
            final_diff += old["class_final"] != new["class_final"]
        out["benign_controls"] = {"compared": n, "differences": len(diff), "first_differences": diff[:20],
                                  "final_class_differs": final_diff}
    f = Path(panel_dir) / "vep_lookups_2026-12-05.csv"
    if gene == "NF1" and f.exists():
        by_site = {(str(r["start"]), r["alleles"]): r for r in by_name.values()}
        n, diff = 0, []
        for old in read_table(f):
            new = by_site.get((str(old["start"]), old["alleles"]))
            if not new:
                continue
            n += 1
            for k in ("hgvs_c_clin", "hgvs_p_clin", "hgvs_c_mane", "am_score", "ds_ag", "ds_al", "ds_dg", "ds_dl"):
                if not _same(old[k], new[k]):
                    diff.append([old["id"], k, old[k], new[k]])
        out["known_answer_panel"] = {"compared": n, "differences": len(diff), "first_differences": diff[:20]}
    return out


# ------------------------------------------------------------------ steps that talk to the service
def _get_json(url, attempts=4):
    """benign_controls._get_json with two differences: a lost connection is retried too, and a plain
    refusal (HTTP 400 or 404) is reported at once instead of after four waits."""
    import requests
    last = "no answer"
    for attempt in range(attempts):
        try:
            r = requests.get(url, headers={"Accept": "application/json"}, timeout=60)
        except requests.RequestException as e:
            last = f"no connection ({type(e).__name__})"
        else:
            if r.status_code == 200:
                try:
                    return r.json()
                except ValueError:
                    last = "the answer was not readable"
            else:
                last = f"HTTP {r.status_code}: {r.text[:200]}"
                if r.status_code in (400, 404):
                    break
        if attempt + 1 < attempts:                      # no wait after the last try
            time.sleep(5 * (attempt + 1))
    raise RuntimeError(f"no answer from {url} ({last})")


def post_full(names, attempts=ATTEMPTS, timeout=TIMEOUT):
    """One request with the options every lookup in the project uses.
    Returns the list of answers, None if the service refuses the request (HTTP 400), or raises ServiceDown."""
    import requests                                     # here, so that nothing needs the network at import
    body = dict(vep_client.OPTIONS, hgvs_notations=list(names))
    last = "no answer"
    for attempt in range(attempts):
        status = None
        try:
            r = requests.post(f"{vep_client.SERVER}/vep/human/hgvs", json=body,
                              headers={"Content-Type": "application/json", "Accept": "application/json"}, timeout=timeout)
        except requests.RequestException as e:
            last = f"no connection ({type(e).__name__})"
        else:
            status = r.status_code
            if status == 200:
                try:
                    data = r.json()
                except ValueError:
                    data = None
                if isinstance(data, list):
                    return data
                last = "the answer was not readable"
            elif status == 400:
                return None
            else:
                last = f"HTTP {status}"
        if attempt + 1 < attempts:                      # no wait after the last try
            wait = 5 * (attempt + 1)
            if status == 429:                           # asked to slow down
                try:
                    wait = max(wait, min(float(r.headers.get("Retry-After", wait)), 300))
                except (TypeError, ValueError):
                    pass
            time.sleep(wait)
    raise ServiceDown(last)


def post_quick(names):
    """One short try, used while the name at fault in a failed request is being looked for."""
    return post_full(names, attempts=QUICK_ATTEMPTS, timeout=QUICK_TIMEOUT)


def lookup(names, post, batch=BATCH, pause=PAUSE, on_batch=None, sleep=time.sleep, quick=None, known_good=None, log=None,
           max_failed=MAX_FAILED_REQUESTS):
    """names -> answers, one request at a time. on_batch(asked, answers, seconds) is called after every
    request that produced answers, so the caller can store them at once.
    Returns {'failed_requests': how many requests got no usable answer, 'left_out': names that end as NO_ANSWER_IN_TIME}.

    Three things can go wrong with a request, and none of them stops the run by itself:
    refused (post returns None)      the request is halved until the refused name stands alone (as
                                     benign_controls.screen_all does); that name gets an answer that says so.
    a name missing from the answer   it is asked again by itself; still missing, it gets an answer that says so.
    no usable answer (ServiceDown)   a name that was answered before ('known_good', then the latest answered
                                     one) is asked again with one short try. If that fails as well the service
                                     is down and ServiceDown is passed on: the caller stops cleanly and a later
                                     start continues. If it works, the failed request is cut in half, each half
                                     asked with one short try, down to single names. A single name that fails
                                     is asked once more after everything else; if it fails again it gets an
                                     answer that says so (NO_ANSWER_IN_TIME), so one name can never hold the
                                     table back. While nothing has been answered yet, up to three names of
                                     the failed request itself are tried one by one instead: any reply shows
                                     that the service is there. More than max_failed failed requests in one
                                     run are passed on as ServiceDown too: a service that fails that often is
                                     better left alone for a while than taken apart name by name.
    """
    quick = quick or post
    good = known_good                                   # a name the service has answered for
    queue = collections.deque((names[i:i + batch], post) for i in range(0, len(names), batch))
    again = []                                          # single names that failed once
    last_round = False
    report = {"failed_requests": 0, "left_out": []}

    def done(chunk, answers, t0):
        if answers and on_batch:
            on_batch(chunk, answers, time.time() - t0)

    while queue or again:
        if not queue:                                   # everything else is done: the second and last try
            queue.extend(([n], quick) for n in again)
            again, last_round = [], True
        chunk, ask = queue.popleft()
        t0 = time.time()
        try:
            records = ask(chunk)
        except ServiceDown as e:
            report["failed_requests"] += 1
            if report["failed_requests"] > max_failed:
                raise ServiceDown(f"{e}; {report['failed_requests']} requests got no answer in this run")
            probes = [good] if good else list(dict.fromkeys([chunk[0], chunk[-1], chunk[len(chunk) // 2]]))
            for name in probes:
                try:
                    reply = quick([name])               # any reply at all means the service is there
                except ServiceDown:
                    continue
                if reply:
                    good = name                         # and this name is the one to ask from now on
                break
            else:
                raise ServiceDown(f"{e}; " + ("a name that was answered before got no answer either" if good else
                                              "single names got no answer either"))
            if log:
                log(f"   a request for {len(chunk)} name(s) got no answer ({e}) while the service answers for others: "
                    + ("cutting it in half to find the name at fault" if len(chunk) > 1 else
                       "the name is left out" if last_round else "the name will be asked once more at the end"))
            if len(chunk) > 1:
                mid = len(chunk) // 2
                queue.extend([(chunk[:mid], quick), (chunk[mid:], quick)])   # at the back: its neighbours first
            elif last_round:
                report["left_out"].append(chunk[0])
                done(chunk, [{"input": chunk[0], "error": NO_ANSWER_IN_TIME}], t0)
            else:
                again.append(chunk[0])
            sleep(pause)
            continue
        if records is None:
            if len(chunk) > 1:
                mid = len(chunk) // 2
                queue.extendleft([(chunk[mid:], ask), (chunk[:mid], ask)])
                sleep(pause)
                continue
            answers = [{"input": chunk[0], "error": REFUSED}]
        else:
            got = {r.get("input"): r for r in records if isinstance(r, dict)}
            answers = [got[n] for n in chunk if n in got]
            missing = [n for n in chunk if n not in got]
            if answers:
                good = answers[-1]["input"]
            if missing and len(chunk) == 1:
                answers = [{"input": chunk[0], "error": UNANSWERED}]
            elif missing:
                queue.extendleft(([n], ask) for n in reversed(missing))
        done(chunk, answers, t0)
        sleep(pause)
    return report


def fetch_reference(chrom, windows, get_json):
    """Reference letters for every window, forward strand: {(start, end): letters}."""
    spellings = ["{c}:{a}..{b}:1", "{c}:{a}-{b}"]      # two ways the service may want a region written
    out = {}
    for lo, hi in windows:
        seq, tried = None, []
        for sp in list(spellings):
            region = sp.format(c=chrom, a=lo, b=hi)
            try:
                ans = get_json(f"{vep_client.SERVER}/sequence/region/human/{region}?content-type=application/json")
                seq = check_sequence(ans, chrom, lo, hi)
            except RuntimeError as e:                   # no answer, or not the letters asked for
                tried.append(f"{region}: {str(e)[:160]}")
                continue
            spellings.remove(sp)
            spellings.insert(0, sp)                     # the spelling that worked is tried first from now on
            break
        if seq is None:
            raise ShapeError(f"no reference sequence for {chrom}:{lo}-{hi} ({' | '.join(tried)})")
        out[(lo, hi)] = seq
    return out


def service_info(get_json):
    """Which release answered. Saved as received; a failure here never stops the run, and never holds it up:
    the real client asks once only."""
    if get_json is _get_json:
        get_json = lambda url: _get_json(url, attempts=1)      # noqa: E731
    out = {}
    for what in ("data", "rest", "software"):
        try:
            out[what] = get_json(f"{vep_client.SERVER}/info/{what}?content-type=application/json")
        except Exception as e:                          # noqa: BLE001  optional information only
            out[what] = f"not available ({type(e).__name__})"
    return out


def make_plan(cfg, flank, get_json):
    """Coordinates and reference letters from Ensembl -> the plan saved next to the answers."""
    tx = get_json(f"{vep_client.SERVER}/lookup/id/{cfg['coords_tx']}?expand=1;content-type=application/json")
    chrom, windows = benign_controls.coding_windows(tx, flank)
    reference = fetch_reference(chrom, windows, get_json)
    return {"gene": cfg["gene"], "flank": flank, "chrom": chrom, "strand": tx.get("strand"),
            "transcript": cfg["coords_tx"], "transcript_version": tx.get("version"),
            "assembly": tx.get("assembly_name"), "windows": [list(w) for w in windows],
            "coding_spans": [list(s) for s in coding_spans(tx)],
            "reference": [{"start": lo, "end": hi, "seq": reference[(lo, hi)]} for lo, hi in windows],
            "fetched": _now(), "service": service_info(get_json), "lookup_options": vep_client.OPTIONS}


def alleles_of(saved):
    """The saved plan -> the list of changes."""
    windows = [tuple(w) for w in saved["windows"]]
    reference = {(r["start"], r["end"]): r["seq"] for r in saved["reference"]}
    return plan(windows, reference, saved["chrom"], saved["gene"], saved["transcript"],
                [tuple(s) for s in saved["coding_spans"]])


def _alive(pid):
    try:
        os.kill(int(pid), 0)
    except (ProcessLookupError, ValueError, TypeError):
        return False
    except OSError:                                      # exists but belongs to someone else
        return True
    return True


def _claim(progress_file):
    """Refuse to start while another run on this computer is still working in the same folder."""
    try:
        old = json.loads(Path(progress_file).read_text())
    except (OSError, ValueError):
        return
    try:
        quiet = (datetime.datetime.now(datetime.timezone.utc) - datetime.datetime.strptime(
            old.get("updated", ""), "%Y-%m-%d %H:%M:%S UTC").replace(tzinfo=datetime.timezone.utc)).total_seconds()
    except (TypeError, ValueError):
        quiet = 1e9
    if (old.get("status") == "running" and old.get("host") == socket.gethostname() and quiet < STALE_SECONDS
            and old.get("pid") != os.getpid() and _alive(old.get("pid"))):
        raise Busy(f"another run of this job is still working (started {old.get('started')}, "
                   f"last sign of life {old.get('updated')}). Let it finish, or close its window first.")


def finish_tables(cfg, saved, out_dir, log=say, panel_dir=PANEL):
    """Stored answers -> table, summary and map. No internet. Returns the summary."""
    gene, out_dir = cfg["gene"], Path(out_dir)
    alleles = alleles_of(saved)
    rows, counts = build_rows(cfg, alleles, out_dir / gene / "raw", log)
    complete = counts["missing"] == 0 and bool(rows)
    table = out_dir / (f"saturation_{gene}.csv" if complete else f"saturation_{gene}_partial.csv")
    write_table(table, rows)
    matrix = missense_matrix(rows)
    write_table(out_dir / f"saturation_{gene}_missense_matrix{'' if complete else '_partial'}.csv", matrix, MATRIX_COLUMNS)
    summary = {"gene": gene, "flank": saved["flank"], "transcript": saved["transcript"],
               "transcript_version": saved.get("transcript_version"), "assembly": saved.get("assembly"),
               "plan_fetched": saved.get("fetched"), "service": saved.get("service"), "table_written": _now(),
               "complete": complete, "counts": counts, "table": table.name, "rules_note": cfg["rules_note"],
               "thresholds": {"alphamissense": [classify.AM_BENIGN, classify.AM_PATHOGENIC],
                              "spliceai": [classify.SPLICEAI_NONE, classify.SPLICEAI_LOW, classify.SPLICEAI_HIGH],
                              "frequency_gate": classify.MAX_CREDIBLE_AF},
               "summary": summarise(rows), "agreement_with_earlier_lookups": compare_with_earlier(rows, gene, panel_dir)}
    _write_json(out_dir / f"saturation_{gene}_summary{'' if complete else '_partial'}.json", summary)
    if complete:                # derived files of a trial or an interrupted run would only mislead now
        for stale in (f"saturation_{gene}_partial.csv", f"saturation_{gene}_missense_matrix_partial.csv",
                      f"saturation_{gene}_summary_partial.json"):
            try:
                (out_dir / stale).unlink()
            except OSError:
                pass
    return summary


def run(gene="NF1", flank=FLANK, out_dir=OUT, limit=None, resume=True, batch=BATCH, pause=PAUSE, transcript=None,
        allow_missing_scores=False, retry_refused=False, get_json=None, post=None, log=say, sleep=time.sleep,
        panel_dir=PANEL):
    """Look up every possible single-letter change of a gene and store the answers.

    A second call continues where the first stopped: answers already stored are never asked again,
    whatever the batch size, the limit or the flank of the earlier call. No stored answer is ever deleted.
    Returns a dict with 'status': 'finished', 'trial_finished' or 'stopped' (with 'reason').
    """
    quick = post_quick if post is None else post          # an injected service (tests) answers both kinds of request
    get_json, post = get_json or _get_json, post or post_full
    out_dir = Path(out_dir)
    gdir, raw = out_dir / gene, out_dir / gene / "raw"
    gdir.mkdir(parents=True, exist_ok=True)
    (out_dir / "NOTICE.txt").write_text(NOTICE)
    progress_file, plan_file = gdir / "progress.json", gdir / f"plan_flank{flank}.json"
    state = {"gene": gene, "flank": flank, "status": "running", "pid": os.getpid(), "host": socket.gethostname(),
             "started": _now(), "updated": _now()}

    def stop(reason, **more):
        state.update(status="stopped", reason=reason, updated=_now())
        _write_json(progress_file, state)
        log(f"STOPPED ({gene}): {reason}")
        return dict(state, **more)

    try:
        _claim(progress_file)
    except Busy as e:
        log(f"NOT STARTED ({gene}): {e}")
        return {"gene": gene, "status": "stopped", "reason": str(e)}
    if not resume and batch_files(raw):
        return stop(f"answers from an earlier run are stored in {raw}. Move that folder away to start again, "
                    f"or run without --fresh to continue.")
    _write_json(progress_file, state)

    # ---- 1. the plan: coordinates and reference letters (fetched once, then read from disk)
    try:
        cfg = gene_config(gene, transcript, get_json)
        if resume and plan_file.exists():
            saved = json.loads(plan_file.read_text())
            if saved.get("transcript") != cfg["coords_tx"]:
                return stop(f"the saved plan is for transcript {saved.get('transcript')}, this run asks for {cfg['coords_tx']}")
        else:
            saved = make_plan(cfg, flank, get_json)
            _write_json(plan_file, saved)
        alleles = alleles_of(saved)
    except ShapeError as e:
        return stop(f"the Ensembl service answered in an unexpected form: {e}")
    except (RuntimeError, OSError) as e:
        return stop(f"the Ensembl service could not be reached for the coordinates ({type(e).__name__}: {str(e)[:200]}). "
                    f"Check the internet connection and double-click again.")
    bases = sum(hi - lo + 1 for lo, hi in saved["windows"])
    log(f"{gene}: {len(saved['windows'])} windows, {bases} bases, {len(alleles)} possible single-letter changes "
        f"(coding exons and {flank} bases either side)")
    known = Path(panel_dir) / f"benign_controls_{gene}.csv"
    if known.exists():
        compared, bad = check_against_known(alleles, [r["name"] for r in read_table(known)])
        if bad:
            return stop(f"the reference letters fetched disagree with {len(bad)} of {compared} changes looked up earlier "
                        f"(first: {bad[0]}). Nothing was looked up.")
        log(f"{gene}: the reference letters agree with {compared} changes looked up earlier")

    # ---- 2. what is still to do
    stored = stored_names(raw, log)
    done = {n for n, real in stored.items() if real or not retry_refused}
    known_good = next((a["name"] for a in alleles if stored.get(a["name"])), None)
    trial = bool(limit) and limit < len(alleles)
    panel = set(panel_names(panel_dir)) & {a["name"] for a in alleles} if gene == "NF1" and trial else set()
    target = trial_sample(alleles, limit, panel)
    todo = [a["name"] for a in target if a["name"] not in done]
    est = estimate(len(todo), batch)
    log(f"{gene}: {len(done & {a['name'] for a in alleles})} already stored; {len(todo)} to look up now"
        + (f" (a trial of {len(target)}: spread over the gene" + (f", with the {len(panel)} single-letter changes of the "
           f"known-answer panel)" if panel else ")") if trial else "")
        + f"; about {est['minutes']} minutes at the pace measured on 2026-12-06")
    state.update(total=len(alleles), target=len(target), done=len(target) - len(todo))
    _write_json(progress_file, state)

    # ---- 3. the lookups, stored after every request
    tally = {"asked": 0, "answered": 0, "errors": 0, "with_spliceai": 0, "missense": 0, "missense_with_am": 0,
             "seconds": 0.0, "requests": 0}

    held = []          # requests set aside: plenty of missense changes and not one AlphaMissense score among them

    def store(asked, answers, n_good, with_sp, n_mis, with_am, seconds):
        write_batch(raw, answers, {"written": _now(), "asked": len(asked)})
        tally["asked"] += len(asked); tally["answered"] += n_good; tally["errors"] += len(answers) - n_good
        tally["with_spliceai"] += with_sp; tally["missense"] += n_mis; tally["missense_with_am"] += with_am
        tally["seconds"] += seconds + pause; tally["requests"] += 1
        stored = tally["answered"] + tally["errors"]
        left = len(todo) - stored
        per = tally["seconds"] / max(stored, 1)
        state.update(done=len(target) - left, updated=_now(), seconds_per_100=round(per * 100, 1),
                     minutes_left=round(left * per / 60, 1))
        _write_json(progress_file, state)
        if tally["requests"] in (3, 10) or tally["requests"] % 25 == 0:
            log(f"   {state['done']} of {len(target)} done; about {state['minutes_left']} minutes left")
        if stored >= 100 and tally["errors"] > 0.05 * stored:
            raise ShapeError(f"{tally['errors']} of the first {stored} changes got no answer from the lookup service: "
                             f"the names do not fit the gene")

    def on_batch(asked, answers, seconds):
        good = [a for a in answers if "error" not in a]
        flats = [flatten_with(cfg, a) for a in good]
        with_sp = sum(1 for f in flats if classify.max_splice_delta(f) is not None)
        if len(good) >= 20 and with_sp == 0 and not allow_missing_scores:
            raise ServiceDown("the answers came back without any SpliceAI score, so they were not stored "
                              "(--allow-missing-scores stores such answers all the same)")
        mis = [f for f in flats if "missense_variant" in classify.terms(f)]
        with_am = sum(1 for f in mis if classify._f(f.get("am_score")) is not None)
        item = (asked, answers, len(good), with_sp, len(mis), with_am, seconds)
        if len(mis) >= 10 and with_am == 0 and not allow_missing_scores:
            # A short stretch without AlphaMissense scores can be real (a part of the gene the score does not
            # cover), so the request is set aside. If scores come back with a later request the stretch was
            # real and everything set aside is stored. If they stay away, the add-on is down: nothing set
            # aside is stored and the run stops, so that no answer is kept without its score.
            held.append(item)
            if len(held) >= AM_GAP_LIMIT:
                held.clear()
                raise ServiceDown(f"{AM_GAP_LIMIT} requests in a row came back without any AlphaMissense score, so they "
                                  f"were not stored (--allow-missing-scores stores such answers all the same)")
            return
        for h in held:
            store(*h)
        held.clear()
        store(*item)

    def lookup_log(text):
        state.update(updated=_now())                      # a sign of life while a failed request is taken apart
        _write_json(progress_file, state)
        log(text)

    trouble = {"failed_requests": 0, "left_out": []}
    try:
        trouble = lookup(todo, post, batch, pause, on_batch, sleep, quick=quick, known_good=known_good, log=lookup_log)
        for h in held:                                    # the run ended inside a short stretch without the score
            store(*h)
        held.clear()
    except ServiceDown as e:
        return stop(f"the lookup service stopped answering ({e}). {state.get('done', 0)} of {len(target)} are stored. "
                    f"Double-click again later: it continues from here.")
    except ShapeError as e:
        return stop(str(e))
    except OSError as e:
        return stop(f"could not write to {raw} ({type(e).__name__}: {e}). Is the disk connected and not full?")
    except KeyboardInterrupt:
        return stop(f"interrupted. {state.get('done', 0)} of {len(target)} are stored. Double-click again to continue.")

    # ---- 4. table, summary, map (from everything stored so far)
    summary = finish_tables(cfg, saved, out_dir, log, panel_dir)
    counts, agree = summary["counts"], summary["agreement_with_earlier_lookups"]
    for label, a in agree.items():
        log(f"{gene}: agreement with {label.replace('_', ' ')}: {a['compared']} compared, {a['differences']} differences"
            + (f" (first: {a['first_differences'][0]})" if a["differences"] else ""))
    if tally["answered"]:
        log(f"{gene}: this run asked {tally['asked']}, got {tally['answered']} answers and {tally['errors']} without one; "
            f"with a SpliceAI score {tally['with_spliceai']}; missense {tally['missense']}, "
            f"with an AlphaMissense score {tally['missense_with_am']}")
    no_am = summary["summary"]["rules"]["missense_without_alphamissense_score_by_window"]
    if no_am:
        log(f"{gene}: {sum(no_am.values())} missense changes have no AlphaMissense score; by window (exons in order "
            f"along the chromosome): {no_am}")
    if trouble["failed_requests"]:
        log(f"{gene}: {trouble['failed_requests']} request(s) got no answer and were repeated in smaller pieces; "
            + (f"{len(trouble['left_out'])} name(s) never got an answer and are rows that say so "
               f"(first: {trouble['left_out'][0]}); --retry-refused asks them again" if trouble["left_out"] else
               "every name got its answer in the end"))
    result = dict(state, counts=counts, table=str(out_dir / summary["table"]), tally=tally, agreement=agree,
                  differences=sum(a["differences"] for a in agree.values()), trouble=trouble)
    if trial and counts["missing"]:
        asked_now = tally["answered"] + tally["errors"]             # the pace of this very trial, per full request
        left = estimate(counts["missing"], batch,
                        tally["seconds"] / asked_now * batch if asked_now else SECONDS_PER_BATCH)
        state.update(status="trial_finished", updated=_now())
        _write_json(progress_file, state)
        log(f"TRIAL FINISHED ({gene}): {counts['answered']} of {counts['planned']} changes are stored. "
            f"The full run needs about {left['minutes']} more minutes.")
        return dict(result, status="trial_finished")
    if counts["missing"]:
        return stop(f"{counts['missing']} changes still have no answer; double-click again to continue", **result)
    state.update(status="finished", updated=_now())
    _write_json(progress_file, state)
    log(f"FINISHED ({gene}): all {counts['planned']} possible single-letter changes have a row; {counts['lookup_errors']} "
        f"of them without an answer (see the column lookup_error). Table: {out_dir / summary['table']}")
    return dict(result, status="finished")


def main(argv=None):
    import argparse
    p = argparse.ArgumentParser(description="Score every possible single-letter change in a gene's coding exons "
                                            "and the bases next to them (needs internet).")
    p.add_argument("--gene", default="NF1")
    p.add_argument("--flank", type=int, default=FLANK)
    p.add_argument("--limit", type=int, default=None)
    p.add_argument("--out", default=str(OUT))
    p.add_argument("--transcript", default=None)
    p.add_argument("--batch", type=int, default=BATCH)
    p.add_argument("--plan-only", action="store_true")
    p.add_argument("--table-only", action="store_true")
    p.add_argument("--fresh", action="store_true")
    p.add_argument("--allow-missing-scores", action="store_true")
    p.add_argument("--retry-refused", action="store_true")
    a = p.parse_args(argv)
    out_dir = Path(a.out)
    if a.plan_only:
        try:
            cfg = gene_config(a.gene, a.transcript, _get_json)
            tx = _get_json(f"{vep_client.SERVER}/lookup/id/{cfg['coords_tx']}?expand=1;content-type=application/json")
            for flank in sorted({a.flank, 20, 50}):
                _, windows = benign_controls.coding_windows(tx, flank)
                bases = sum(hi - lo + 1 for lo, hi in windows)
                e = estimate(bases * 3, a.batch)
                say(f"{a.gene}, {flank} bases either side: {len(windows)} windows, {bases} bases, {e['alleles']} changes, "
                    f"{e['requests']} requests, about {e['minutes']} minutes, about {e['stored_answers_mb']} MB of stored "
                    f"answers ({e['raw_answers_mb_before_compression']} MB before compression) and a table of about {e['table_mb']} MB")
        except (ShapeError, RuntimeError, OSError) as e:
            say(f"STOPPED: {type(e).__name__}: {e}")
            return 2
        return 0
    if a.table_only:
        plan_file = out_dir / a.gene / f"plan_flank{a.flank}.json"
        if not plan_file.exists():
            say(f"STOPPED: no saved plan at {plan_file}; the job has not been run for {a.gene} with flank {a.flank}")
            return 2
        saved = json.loads(plan_file.read_text())
        known = a.gene in GENES and not a.transcript
        cfg = gene_config(a.gene, None if known else (a.transcript or saved["transcript"]))
        s = finish_tables(cfg, saved, out_dir)
        say(f"FINISHED ({a.gene}): table rebuilt from stored answers: {s['counts']}; file {s['table']}")
        return 0
    res = run(a.gene, a.flank, out_dir, a.limit, resume=not a.fresh, batch=a.batch, transcript=a.transcript,
              allow_missing_scores=a.allow_missing_scores, retry_refused=a.retry_refused)
    if res["status"] == "stopped":
        return 2
    if res.get("differences"):
        say(f"CHECK FAILED ({a.gene}): {res['differences']} values differ from lookups made earlier; "
              f"see saturation_{a.gene}_summary*.json before using the table")
        return 3
    return 0


if __name__ == "__main__":
    sys.exit(main())
