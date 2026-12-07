"""One tidy variant name -> one looked-up, checked record. Used by the single report and by cohort scoring.

Both doors into the tool go through resolve(), so a variant gets the same reading whichever way it comes in.

What is checked, in this order (tool version 0.2.1):
1. Intron positions must count from the edge of an exon. The lookup service does not check this:
   asked for 'c.589-2A>G' it answers for c.587A>G. A name that fails is read another way only when
   exactly one other reading fits the gene; otherwise it goes to a person.
2. The reference base in the name must be the gene's base (the service checks this for single-letter
   changes). In cohort scoring a neighbouring name is accepted only when it is the single one that fits
   the gene and gives the protein change the paper reports.
3. An insertion or deletion is looked up as written and as the service re-spells it
   (see vep_client.merge_lookups).
4. Bases that the source printed after 'del' or 'dup' must be the gene's bases at that place. If they
   are not: in an old-style name that gives two positions and fewer bases ('c.932_933delG'), the position
   inside that range where the printed bases stand letter for letter is taken, if there is exactly one.
   For any other name the position is kept when the source's protein change confirms it; a neighbouring
   position is taken only when it is the single one that holds the printed bases letter for letter AND
   gives the very protein change the source reports. Otherwise the row is flagged and left as written.

Two rules hold throughout. Nothing is decided while a lookup that could change the decision is still
unanswered: the row is reported as waiting. And nothing is changed silently: every step that alters a
name is returned in 'notes'.
"""
from . import hgvs_tools, vep_client

NOT_AT_EDGE = "is not a position next to an exon edge"
TWO_WAYS = "can be read two ways"


def _positions_of(flat):
    return {hgvs_tools.first_p_position(flat.get("hgvs_p_clin")), hgvs_tools.first_p_position(flat.get("hgvs_p_mane"))} - {None}


def _protein_agrees(paper_p, flat):
    """True when a paper's protein position is absent or lies within two residues of the lookup's (either numbering)."""
    rp = hgvs_tools.first_p_position(paper_p)
    got = _positions_of(flat)
    if not rp or not got:
        return True              # nothing to compare: for an intron change the paper's value is an RNA-level result
    return any(abs(rp - g) <= 2 for g in got)


def _protein_confirms(paper_p, flat):
    """True only when the paper states a protein change and the lookup gives that very change (in either numbering)."""
    return any(hgvs_tools.protein_same(paper_p, flat.get(k)) for k in ("hgvs_p_clin", "hgvs_p_mane"))


def _describe(flat):
    return f"{flat.get('hgvs_c_clin', '')} {flat.get('hgvs_p_clin', '')}".strip()


def _standard_spelling(note, numbering, flat, fetch, out):
    """Step 3: pool the lookup as written with the lookup of the service's own spelling."""
    if numbering == "genomic" or not vep_client.is_indel(note):
        return flat
    respelled = flat["hgvs_c_mane"] if numbering == "mane" else flat["hgvs_c_clin"]
    if not respelled or respelled == note:
        return flat
    name2 = vep_client.lookup_name(respelled, numbering)
    rec2 = fetch([name2])[name2]
    if "error" in rec2:
        if vep_client.is_pending(rec2):
            out["pending"] = True
            out["notes"].append(("pending", f"the standard spelling {respelled} has not been looked up yet"))
        else:
            # the service refused its own spelling: say so, the row rests on the name as written alone
            out["flags"].append("second_spelling_unavailable")
            out["notes"].append(("spelling", f"the service gave no result for its own spelling {respelled}; "
                                             f"the result rests on {note} as written"))
        return flat
    merged = vep_client.merge_lookups(vep_client.flatten(rec2), flat)
    out["name"] = f"{name2} (typed as {note})"
    if merged.get("spelling_note") == "splice_signal_kept":
        out["notes"].append(("spelling", f"written as {note} or as {respelled} this is the same change; one spelling "
                                         "seems to remove the splice signal, the other shows it is still in place"))
    return merged


def _finish(out, note, numbering, flat, fetch):
    out.update(used=note, numbering=numbering, name=vep_client.lookup_name(note, numbering))
    out["flat"] = _standard_spelling(note, numbering, flat, fetch, out)
    return out


def resolve(note, numbering, fetch, paper_p="", printed=None, auto_repair=False):
    """note: tidy notation from hgvs_tools.read_variant_name; fetch: {lookup name: record} function.

    auto_repair=True (cohort scoring) accepts a single fitting neighbour; False (a person typing one name)
    offers the neighbours as suggestions instead. Three repairs are made in both modes because the source
    itself settles them: a hyphen that can only be a range, a hyphen settled by the printed bases, and an
    old-style two-position name whose printed base stands at exactly one of the two positions.

    Returns {'flat': row or None, 'used': notation finally used, 'numbering': ..., 'name': lookup name,
             'notes': [(kind, text)], 'error': '', 'suggestions': [text], 'pending': bool, 'flags': [..],
             'structural': bool}.  structural=True: the name, once read correctly, covers whole exons and is
             classed by the exon-level rule; there is no lookup row.
    """
    out = {"flat": None, "used": note, "numbering": numbering, "name": vep_client.lookup_name(note, numbering),
           "notes": [], "error": "", "suggestions": [], "pending": False, "flags": [], "structural": False}

    # ---- 0. 'c.61-62delAG': a place in the intron, or the range c.61_62? The printed bases decide.
    if printed and printed.get("or_range"):
        other = printed["or_range"]
        names = {note: vep_client.lookup_name(note, numbering), other: vep_client.lookup_name(other, numbering)}
        got = fetch(list(names.values()))
        if any(vep_client.is_pending(got[nm]) for nm in names.values()):
            out["pending"] = True
            out["error"] = f"{note}: {TWO_WAYS} ({note} or {other}); the lookups that settle it are still missing ({vep_client.PENDING})"
            return out
        fits = [(n, vep_client.flatten(got[nm])) for n, nm in names.items()
                if "error" not in got[nm] and hgvs_tools.printed_exactly(printed, vep_client.flatten(got[nm]).get("alleles"))]
        if len(fits) != 1:
            out["error"] = (f"{note}: {TWO_WAYS}, {note} or {other}, and the printed bases {printed['bases']} "
                            + ("stand at both places." if len(fits) == 2 else "stand at neither place."))
            return out
        n, flat = fits[0]
        if n == other:
            out["notes"].append(("name_repaired", f"'-' read as a range: the printed bases {printed['bases']} stand at {other}, "
                                                  f"not at the intron position {note}"))
        else:
            out["notes"].append(("name_checked", f"read as written: the printed bases {printed['bases']} stand at the intron "
                                                 f"position {note}, not at {other}"))
        return _finish(out, n, numbering, flat, fetch)

    # ---- 1. intron positions must count from an exon edge
    if hgvs_tools.anchor_problems(note, numbering):
        bad = ", ".join("c." + b for b in hgvs_tools.anchor_problems(note, numbering))
        alts = hgvs_tools.alternative_readings(note, numbering)
        ask = [(num, n) for num, n, _, _ in alts if not hgvs_tools.spans_whole_exon(n, num)]
        got = fetch([vep_client.lookup_name(n, num) for num, n in ask]) if ask else {}
        fits, waiting = [], False
        for num, n, why, kind in alts:
            if hgvs_tools.spans_whole_exon(n, num):
                fits.append((num, n, why, kind, None))          # read this way it is an exon-level change: no lookup
                continue
            rec = got.get(vep_client.lookup_name(n, num), {"error": "missing"})
            if "error" in rec:
                waiting = waiting or vep_client.is_pending(rec)
                continue
            flat = vep_client.flatten(rec)
            if printed and hgvs_tools.verify_printed(printed, flat.get("alleles")) is False:
                continue
            if kind == "range" and not _protein_agrees(paper_p, flat):
                continue
            fits.append((num, n, why, kind, flat))
        if waiting:
            out["pending"] = True
            out["error"] = f"{note}: {bad} {NOT_AT_EDGE}; the other readings have not all been looked up yet ({vep_client.PENDING})"
            return out
        if len(fits) == 1 and (auto_repair or fits[0][3] == "range"):
            num, n, why, kind, flat = fits[0]
            out["notes"].append(("name_repaired", f"{bad} {NOT_AT_EDGE}; read as {n} ({why})"))
            if flat is None:
                out.update(used=n, numbering=num, structural=True)
                out["notes"].append(("structural", "covers one or more whole exons: handled as an exon-level deletion or duplication"))
                return out
            return _finish(out, n, num, flat, fetch)
        out["suggestions"] = [(f"{_describe(f[4])} ({f[2]})" if f[4] else f"{f[1]}, an exon-level change ({f[2]})") for f in fits]
        out["error"] = f"{note}: {bad} {NOT_AT_EDGE}."
        return out

    # ---- 2. the lookup itself
    rec = fetch([out["name"]])[out["name"]]
    if "error" in rec:
        out["error"] = rec["error"]
        out["pending"] = vep_client.is_pending(rec)
        if "does not match reference allele" in rec["error"]:
            tries = hgvs_tools.candidate_repairs(note, numbering)
            names = [vep_client.lookup_name(n, num) for num, n, _ in tries]
            got = fetch(names) if names else {}
            hits, waiting, rp = [], False, hgvs_tools.first_p_position(paper_p)
            for (num, n, why), nm in zip(tries, names):
                r2 = got.get(nm, {"error": "missing"})
                if "error" in r2:
                    waiting = waiting or vep_client.is_pending(r2)
                    continue
                flat = vep_client.flatten(r2)
                out["suggestions"].append(f"{_describe(flat)} ({why})")
                shown = flat["hgvs_p_clin"] if num == "clinical" else flat["hgvs_p_mane"]
                if rp and hgvs_tools.first_p_position(shown) == rp:
                    hits.append((num, flat, why))
            if waiting:
                out["pending"] = True          # a neighbour not yet looked up could be the one that fits
                return out
            # cohort scoring: the single neighbour that fits the gene AND the protein change in the paper
            if auto_repair and numbering == "clinical" and len(hits) == 1:
                num, flat, why = hits[0]
                used = flat["hgvs_c_clin"]
                out["notes"].append(("name_repaired", f"{note} does not fit the gene; {used} does and gives the protein change in the paper ({why})"))
                out.update(used=used, error="", pending=False, suggestions=[], flat=flat)
                return out
        return out
    flat_written = vep_client.flatten(rec)

    # ---- 4. printed bases must be the gene's bases (checked on the lookup as written, before pooling)
    if printed and hgvs_tools.verify_printed(printed, flat_written.get("alleles")) is False:
        seq = flat_written.get("alleles", "").partition("/")[2 if printed["kind"] == "dup" else 0]
        differ = f"the source prints {printed['bases']} but the gene has {seq} at {note}"
        old_style = bool(printed.get("within"))
        written_confirmed = _protein_confirms(paper_p, flat_written)
        fits, waiting = [], False
        if old_style or not written_confirmed:
            alts = hgvs_tools.printed_alternatives(note, printed)
            names = [vep_client.lookup_name(n, numbering) for n, _ in alts]
            got = fetch(names) if names else {}
            for (n, why), nm in zip(alts, names):
                r2 = got.get(nm, {"error": "missing"})
                if "error" in r2:
                    waiting = waiting or vep_client.is_pending(r2)
                    continue
                f2 = vep_client.flatten(r2)
                if not hgvs_tools.printed_exactly(printed, f2.get("alleles")):
                    continue
                if old_style:
                    # 'c.932_933delG': the source names two positions and one base. The position that holds
                    # that base is the one meant, unless only the other one gives the source's protein change.
                    if written_confirmed and not _protein_confirms(paper_p, f2):
                        continue
                elif not _protein_confirms(paper_p, f2):
                    # anywhere else a neighbouring position is believed only if the source's protein change confirms it
                    continue
                fits.append((n, why, f2))
        if waiting:
            out["pending"] = True
            out["notes"].append(("pending", f"{differ}; the neighbouring positions have not all been looked up yet"))
            out["flags"].append("printed_bases_differ")
        elif len(fits) == 1:
            n, why, f2 = fits[0]
            out["notes"].append(("name_repaired", f"{differ}; read as {n} ({why})"))
            return _finish(out, n, numbering, f2, fetch)
        elif written_confirmed:
            # the position gives exactly the protein change the source reports: the printed letters are the slip
            out["notes"].append(("bases_differ", f"{differ}; the position gives the protein change in the source, so it was kept"))
            out["flags"].append("printed_bases_differ")
        else:
            out["notes"].append(("bases_differ", f"{differ}; no single neighbouring position is confirmed, so the position was used as written"))
            out["flags"].append("printed_bases_differ")

    # ---- 3. as written and as the service re-spells it
    out["flat"] = _standard_spelling(note, numbering, flat_written, fetch, out)
    return out
