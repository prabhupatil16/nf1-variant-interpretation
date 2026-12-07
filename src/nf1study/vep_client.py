"""Variant lookups from the Ensembl VEP web service (AlphaMissense + SpliceAI + REVEL + gnomAD + ClinVar).

Needs open internet, so this part runs on the Mac, not in the cloud workspace.
Every raw answer is saved to disk (cache_dir) so that a re-run gives identical numbers
and does not depend on the service still returning the same thing later.
"""
import json
import time
from pathlib import Path

SERVER = "https://rest.ensembl.org"
CLIN_TX = "ENST00000356175"   # NM_000267.3 numbering
MANE_TX = "ENST00000358273"   # NM_001042492.3 numbering
TX_FOR = {"clinical": CLIN_TX, "mane": MANE_TX}
OPTIONS = {"AlphaMissense": 1, "SpliceAI": 2, "REVEL": 1, "mane": 1, "hgvs": 1, "numbers": 1, "domains": 1}
RASGAP_DOMAIN_IDS = {"SM00323", "PF00616"}


def lookup_name(notation, numbering="clinical"):
    """'c.5425C>T' + 'clinical' -> 'ENST00000356175:c.5425C>T'. Genomic names are passed through."""
    return notation if numbering == "genomic" else f"{TX_FOR[numbering]}:{notation}"


MAX_NAME = 200   # file systems cap one file name at 255 bytes


def _cache_file(cache_dir, notation):
    safe = notation.replace(">", "gt").replace(":", "_").replace("+", "p").replace("*", "x").replace("/", "_")
    if len(safe) > MAX_NAME:
        # A long insertion written out in full (found 2026-12-06: it stopped the whole bulk run).
        # The start of the name is kept for a human reader; the fingerprint keeps it unique.
        import hashlib
        safe = safe[:MAX_NAME - 20] + "_" + hashlib.sha1(notation.encode()).hexdigest()[:16]
    return Path(cache_dir) / f"{safe}.json"


PENDING = "not looked up yet (offline run): needs one run with internet"
NO_SERVICE = "no answer from the lookup service"      # the name was not answered; asking again later may work
RETRY_AFTER = 300        # seconds before a service that did not answer is tried again in the same run
GIVE_UP_AFTER = 3        # requests in a row without any answer before the service is taken to be down
_down_since = [None]
_silent = [0]            # requests in a row that got no answer at all, counted across calls


def _is_down():
    """True while a service that stopped answering is being left alone; after RETRY_AFTER seconds it gets one more try."""
    if _down_since[0] is None:
        return False
    if time.time() - _down_since[0] < RETRY_AFTER:
        return True
    _down_since[0] = None
    _silent[0] = GIVE_UP_AFTER - 1          # one more unanswered request and it is taken to be down again
    return False


def _heard(answered):
    """Keep count of unanswered requests. One slow name must not stop the others; a dead service must not stall a run."""
    if answered:
        _silent[0] = 0
        _down_since[0] = None
        return
    _silent[0] += 1
    if _silent[0] >= GIVE_UP_AFTER:
        _down_since[0] = time.time()


def is_pending(record):
    """True when a name has simply not been answered yet: an offline run, or a service that did not respond."""
    e = (record or {}).get("error", "")
    return PENDING in e or NO_SERVICE in e


def _post(names, timeout, attempts):
    """One request to the service. -> (response or None, error text)."""
    import requests  # imported here so that offline tests do not need it
    last_error = ""
    for attempt in range(attempts):
        try:
            r = requests.post(f"{SERVER}/vep/human/hgvs", json=dict(OPTIONS, hgvs_notations=names),
                              headers={"Content-Type": "application/json", "Accept": "application/json"}, timeout=timeout)
        except requests.RequestException as e:
            last_error = f"{NO_SERVICE}: no connection ({type(e).__name__})"
            time.sleep(3 * (attempt + 1))
            continue
        if r.status_code in (200, 400):
            return r, ""        # 400 = a name the service cannot read: retrying will not help
        # 429 (too many requests) or a server error: not an answer about the name, so never stored
        last_error = f"{NO_SERVICE}: it replied with an error of its own (HTTP {r.status_code})"
        time.sleep(3 * (attempt + 1))
    return None, last_error


def fetch(notations, cache_dir, batch=100, pause=0.5, offline=False, say=None):
    """notations: list like 'ENST00000356175:c.5425C>T'. Returns {notation: record or {'error': ...}}.

    offline=True answers from the saved files only and reports the rest as not looked up.
    A batch that fails or contains a name the service cannot read is repeated one name at a time,
    so that one bad or slow name can never hold back the others (found 2026-12-06).
    Only two things are ever stored: an answer, and a refusal of the name itself (HTTP 400). A time-out,
    "too many requests" or a server error says nothing about the name and is reported as not answered.
    """
    out, todo = {}, []
    if cache_dir is not None:
        Path(cache_dir).mkdir(parents=True, exist_ok=True)
    for n in dict.fromkeys(notations):
        f = _cache_file(cache_dir, n) if cache_dir is not None else None
        if f is not None and f.exists():
            out[n] = json.loads(f.read_text())
        else:
            todo.append(n)
    if offline:
        for n in todo:
            out[n] = {"error": PENDING}
        return out
    if todo and _is_down():
        # the service did not answer a moment ago: do not wait on it again for every single name
        for n in todo:
            out[n] = {"error": f"{NO_SERVICE}: no connection, it stopped answering earlier in this run"}
        return out

    def keep(n, rec):
        # A refusal by the service (HTTP 400: the name does not fit the gene) is saved too,
        # so that a later run without internet repeats the same repair instead of stalling.
        if cache_dir is not None and ("error" not in rec or "(HTTP 400)" in rec["error"]):
            try:
                _cache_file(cache_dir, n).write_text(json.dumps(rec))
            except OSError:
                pass            # an answer that cannot be saved is still used in this run
        out[n] = rec

    def one(n):
        if _is_down():
            # the service is not answering: do not spend two minutes on every remaining name
            return {"error": f"{NO_SERVICE}: no connection, gave up after {GIVE_UP_AFTER} requests in a row got no answer"}
        r, err = _post([n], timeout=60, attempts=2)
        _heard(r is not None)
        if r is None:
            return {"error": err}
        if r.status_code == 200:
            got = [rec for rec in r.json() if isinstance(rec, dict)]
            if got:
                return got[0]
        return {"error": f"no result (HTTP {r.status_code}): {r.text[:200]}"}

    for i in range(0, len(todo), batch):
        chunk = todo[i:i + batch]
        if say and len(todo) > 1:
            say(f"   looking up {i + 1} to {i + len(chunk)} of {len(todo)}")
        got = {}
        if len(chunk) > 1:
            r, _ = _post(chunk, timeout=120, attempts=2)
            _heard(r is not None)
            if r is not None and r.status_code == 200:
                got = {rec.get("input"): rec for rec in r.json() if isinstance(rec, dict)}
        for n in chunk:
            keep(n, got[n] if n in got else one(n))
        time.sleep(pause)
    return out


def _tx(record, tx_id):
    for t in record.get("transcript_consequences", []):
        if t.get("transcript_id", "").split(".")[0] == tx_id:
            return t
    return {}


def _short(hgvs):
    return hgvs.split(":", 1)[1] if hgvs and ":" in hgvs else (hgvs or "")


def flatten(record):
    """One VEP record -> the flat row used everywhere else in the project.

    Scores are read on the classic transcript (NM_000267). The one exception is the 63-nucleotide
    exon that only the longer transcript (NM_001042492) contains: there the longer transcript is used
    and 'scored_on' says so.
    """
    clin, mane = _tx(record, CLIN_TX), _tx(record, MANE_TX)
    use, scored_on = (clin, "clinical") if clin else (mane, "mane")
    if clin and mane and "exon" in mane and "exon" not in clin:
        use, scored_on = mane, "mane"
    am = use.get("alphamissense") or {}
    sp = use.get("spliceai") or {}
    domain_ids = {d.get("name") for t in (clin, mane) for d in (t.get("domains") or [])}
    named = sorted({f"{d.get('db')}:{d.get('name')}" for t in (clin, mane) for d in (t.get("domains") or [])
                    if d.get("db") in ("Pfam", "SMART")})
    alt = (record.get("allele_string") or "/").split("/")[-1]
    ex, ge, sig, sig_alt, rs, cv = None, None, set(), set(), set(), set()
    for c in record.get("colocated_variants", []):
        fr = (c.get("frequencies") or {}).get(alt) or {}
        if "gnomade" in fr:
            ex = max(ex or 0, fr["gnomade"])
        if "gnomadg" in fr:
            ge = max(ge or 0, fr["gnomadg"])
        sig.update(c.get("clin_sig") or [])
        for item in (c.get("clin_sig_allele") or "").split(";"):   # 'T:pathogenic;G:likely_pathogenic'
            allele, _, value = item.partition(":")
            if allele == alt and value:
                sig_alt.update(value.split("/"))
        if str(c.get("id", "")).startswith("rs"):
            rs.add(c["id"])
        cv.update(v for v in ((c.get("var_synonyms") or {}).get("ClinVar") or []) if str(v).startswith("VCV"))
    return {
        "hgvs_c_clin": _short(clin.get("hgvsc")), "hgvs_p_clin": _short(clin.get("hgvsp")),
        "hgvs_c_mane": _short(mane.get("hgvsc")), "hgvs_p_mane": _short(mane.get("hgvsp")),
        "chrom": record.get("seq_region_name"), "start": record.get("start"), "end": record.get("end"),
        "alleles": record.get("allele_string"),
        "consequence": "&".join(use.get("consequence_terms") or []),
        "am_score": am.get("am_pathogenicity", ""), "am_class": am.get("am_class", ""),
        "revel": use.get("revel", ""),   # added in version 0.3 (the ClinGen NF1 panel's missense tool)
        "ds_ag": sp.get("DS_AG", ""), "ds_al": sp.get("DS_AL", ""), "ds_dg": sp.get("DS_DG", ""), "ds_dl": sp.get("DS_DL", ""),
        "dp_ag": sp.get("DP_AG", ""), "dp_al": sp.get("DP_AL", ""), "dp_dg": sp.get("DP_DG", ""), "dp_dl": sp.get("DP_DL", ""),
        "in_rasgap_domain": 1 if domain_ids & RASGAP_DOMAIN_IDS else 0,
        "clinvar_sig": "|".join(sorted(sig)),
        "gnomad_exome_af": "" if ex is None else ex, "gnomad_genome_af": "" if ge is None else ge,
        # added in version 0.2
        "scored_on": scored_on,
        "exon_clin": clin.get("exon", ""), "intron_clin": clin.get("intron", ""),
        "exon_mane": mane.get("exon", ""), "intron_mane": mane.get("intron", ""),
        "protein_pos_clin": clin.get("protein_start", ""), "protein_pos_mane": mane.get("protein_start", ""),
        "amino_acids": use.get("amino_acids", ""), "codons": use.get("codons", ""),
        "domains": "|".join(named), "rs_ids": "|".join(sorted(rs)), "clinvar_ids": "|".join(sorted(cv)),
        # ClinVar entries for exactly this allele ('clinvar_sig' above covers every allele at the position)
        "clinvar_sig_this_allele": "|".join(sorted(sig_alt)),
    }


def is_indel(notation):
    return any(k in (notation or "") for k in ("del", "dup", "ins"))


CANONICAL_SITE_TERMS = ("splice_acceptor_variant", "splice_donor_variant")


def _touches_site(row):
    return any(t in (row.get("consequence") or "").split("&") for t in CANONICAL_SITE_TERMS)


def merge_lookups(first, second):
    """Combine two lookups of the same insertion or deletion, written two ways.

    The service matches gnomAD and ClinVar entries by the position as written, so an insertion or
    deletion inside a repeat can be matched under one spelling and missed under another. The variant
    is therefore looked up as written and as the service itself re-spells it, and the matches are pooled:
    the higher frequency is kept and the ClinVar entries are united.

    'first' is the record for the standard (3'-most) spelling, 'second' the record as written.
    The consequence of the standard spelling is kept, with one exception. If one spelling seems to
    remove the two-letter splice signal and the other leaves it in place, the spelling that leaves it in
    place is kept: both spellings describe the very same resulting sequence, so the signal is still
    there. (c.1527+1_1527+4del is the same as c.1527+4_1527+7del; c.2707_2850del the same as c.2709_2850+2del.)
    The returned row then carries spelling_note = 'splice_signal_kept'. In such a row the names shown are
    the standard ones, while position, alleles and consequence are those of the spelling that was kept.
    """
    base = first
    note = ""
    if _touches_site(first) != _touches_site(second):
        base = second if _touches_site(first) else first
        note = "splice_signal_kept"
    out = dict(base)
    for k in ("gnomad_exome_af", "gnomad_genome_af"):
        vals = [v for v in (first.get(k), second.get(k)) if v not in ("", None)]
        out[k] = max(vals) if vals else ""
    for k in ("clinvar_sig", "clinvar_sig_this_allele", "rs_ids", "clinvar_ids"):
        items = sorted({x for v in (first.get(k), second.get(k)) for x in (v or "").split("|") if x})
        out[k] = "|".join(items)
    for k in ("hgvs_c_clin", "hgvs_c_mane", "hgvs_p_clin", "hgvs_p_mane"):
        out[k] = first.get(k) or out.get(k, "")          # the name shown is always the standard one
    out["spelling_note"] = note
    return out
