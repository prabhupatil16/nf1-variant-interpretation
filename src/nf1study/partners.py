"""Where a neurofibromin position sits relative to RAS, SPRED1 and the lipid-binding module.

Descriptive only. Nothing in this module enters the class, the scores or the evidence codes.

Three tables are read, each made elsewhere in the project from published sources:
  contacts   src/nf1study/resources/complex_contacts.csv    smallest distance of each residue to RAS and to
             SPRED1 in four crystal structures (made by complex_contacts.py; MANE numbering)
  regions    data/annotations/neurofibromin_regions.csv     the Sec14-PH lipid module and the SPRED1 route
             (classic numbering, as in the papers)
  variants   data/annotations/sec14ph_patient_variants.csv  patient variants of the lipid module that were
             studied in the laboratory (classic numbering)

What a line may say: where the position sits ("touches RAS in the crystal structure 6OB2", "lies in the
Sec14-like domain"), and a published laboratory finding for the exact variant that was studied.
What a line may not say: that the change in the report alters binding, recruitment or stability. A contact
or a region says where a change sits, not what it does (REPORT_COMPLEX_CONTACTS.md, REPORT_REGIONS.md).

Numbering. The report and the contact table use the MANE protein (2839 amino acids); the region and variant
tables use the classic protein (2818 amino acids). hgvs_tools converts between them. The amino acids that
only the longer protein has (hgvs_tools.P_SHIFT of them, from hgvs_tools.P_SHIFT_START) have no classic
number, so no region statement is made for them.

Pure Python, and every table can be given as text, so the same code runs in the no-install web page:
    set_tables(contacts_csv_text, regions_csv_text, variants_csv_text)

    describe(1276, "R", "Q")                 one position (MANE number, one-letter amino acids)
    describe_protein_change("p.Arg1276Gln")  the same from a MANE protein name; also in-frame changes
    section(info)                            {"title", "lead", "rows", "notes"}, the shape report.py renders
"""
import csv
import html
import io
import re
from pathlib import Path

from . import hgvs_tools
from .structure_features import THREE

HERE = Path(__file__).resolve().parent
CONTACTS = HERE / "resources" / "complex_contacts.csv"
REGIONS = HERE.parents[1] / "data" / "annotations" / "neurofibromin_regions.csv"
VARIANTS = HERE.parents[1] / "data" / "annotations" / "sec14ph_patient_variants.csv"
RESOURCE = HERE / "resources" / "partner_context.csv"
SOURCES_FILE = HERE.parents[1] / "data" / "annotations" / "partner_sources.csv"

CONTACT, NEAR = 4.5, 8.0     # angstrom; the cut-offs used by complex_contacts.py (tests compare the two)
TITLE = "Partners and lipid module"
ONE = {k.capitalize(): v for k, v in THREE.items()}          # 'Arg' -> 'R'

# The four crystal structures behind the contact table, as recorded in REPORT_COMPLEX_CONTACTS.md
# (entry pages read on 2026-12-06). 'pmid' points into SOURCES below.
COMPLEX_STRUCTURES = {
    "6OB2": {"holds": "wild-type KRAS with the GAP-related domain of neurofibromin", "resolution": "2.85", "pmid": "31611389"},
    "6OB3": {"holds": "G13D KRAS with the GAP-related domain of neurofibromin", "resolution": "2.10", "pmid": "31611389"},
    "6V65": {"holds": "KRAS with the GAP-related domain of neurofibromin and the EVH1 domain of SPRED1", "resolution": "2.76", "pmid": "32697994"},
    "6V6F": {"holds": "Q61L KRAS with the GAP-related domain of neurofibromin and the EVH1 domain of SPRED1", "resolution": "2.54", "pmid": "32697994"},
}

# Full references, retrieved from PubMed on 2026-12-06 (author lists, titles, volume, issue and pages as
# PubMed gives them). Which structure belongs to which paper comes from REPORT_COMPLEX_CONTACTS.md and
# data/annotations/sec14ph_structures.csv. tests/test_partners.py checks every PMID and DOI against those files.
SOURCES = [
    {"pmid": "31611389", "short": "Rabara et al. 2019",
     "authors": "Rabara D, Tran TH, Dharmaiah S, Stephens RM, McCormick F, Simanshu DK, Holderfield M",
     "title": "KRAS G13D sensitivity to neurofibromin-mediated GTP hydrolysis.",
     "journal": "Proc Natl Acad Sci U S A", "year": "2019", "volume": "116", "issue": "44", "pages": "22122-22131",
     "doi": "10.1073/pnas.1908353116", "pdb": "6OB2|6OB3", "used_for": "contacts with RAS"},
    {"pmid": "32697994", "short": "Yan et al. 2020",
     "authors": "Yan W, Markegard E, Dharmaiah S, Urisman A, Drew M, Esposito D, Scheffzek K, Nissley DV, McCormick F, Simanshu DK",
     "title": "Structural Insights into the SPRED1-Neurofibromin-KRAS Complex and Disruption of SPRED1-Neurofibromin Interaction by Oncogenic EGFR.",
     "journal": "Cell Rep", "year": "2020", "volume": "32", "issue": "3", "pages": "107909",
     "doi": "10.1016/j.celrep.2020.107909", "pdb": "6V65|6V6F", "used_for": "contacts with RAS and SPRED1"},
    {"pmid": "16397625", "short": "D'Angelo et al. 2006",
     "authors": "D'Angelo I, Welti S, Bonneau F, Scheffzek K",
     "title": "A novel bipartite phospholipid-binding module in the neurofibromatosis type 1 protein.",
     "journal": "EMBO Rep", "year": "2006", "volume": "7", "issue": "2", "pages": "174-9",
     "doi": "10.1038/sj.embor.7400602", "pdb": "2D4Q", "used_for": "structure of the Sec14-PH lipid module; lid and lock residues"},
    {"pmid": "17187824", "short": "Welti et al. 2007",
     "authors": "Welti S, Fraterman S, D'Angelo I, Wilm M, Scheffzek K",
     "title": "The sec14 homology module of neurofibromin binds cellular glycerophospholipids: mass spectrometry and structure of a lipid complex.",
     "journal": "J Mol Biol", "year": "2007", "volume": "366", "issue": "2", "pages": "551-62",
     "doi": "10.1016/j.jmb.2006.11.055", "pdb": "2E2X", "used_for": "lipids bound in the Sec14 cage"},
    {"pmid": "21089070", "short": "Welti et al. 2011",
     "authors": "Welti S, Kühn S, D'Angelo I, Brügger B, Kaufmann D, Scheffzek K",
     "title": "Structural and biochemical consequences of NF1 associated nontruncating mutations in the Sec14-PH module of neurofibromin.",
     "journal": "Hum Mutat", "year": "2011", "volume": "32", "issue": "2", "pages": "191-7",
     "doi": "10.1002/humu.21405", "pdb": "3P7Z|3PEG|3PG7", "used_for": "patient variants of the Sec14-PH module studied in the laboratory"},
    {"pmid": "22751498", "short": "Stowe et al. 2012",
     "authors": "Stowe IB, Mercado EL, Stowe TR, Bell EL, Oses-Prieto JA, Hernández H, Burlingame AL, McCormick F",
     "title": "A shared molecular mechanism underlies the human rasopathies Legius syndrome and Neurofibromatosis-1.",
     "journal": "Genes Dev", "year": "2012", "volume": "26", "issue": "13", "pages": "1421-6",
     "doi": "10.1101/gad.190876.112", "pdb": "", "used_for": "SPRED1 brings neurofibromin to the membrane"},
    {"pmid": "27313208", "short": "Dunzendorfer-Matt et al. 2016",
     "authors": "Dunzendorfer-Matt T, Mercado EL, Maly K, McCormick F, Scheffzek K",
     "title": "The neurofibromin recruitment factor Spred1 binds to the GAP related domain without affecting Ras inactivation.",
     "journal": "Proc Natl Acad Sci U S A", "year": "2016", "volume": "113", "issue": "27", "pages": "7497-502",
     "doi": "10.1073/pnas.1607298113", "pdb": "", "used_for": "the part of the GAP domain that SPRED1 binds"},
]
SOURCE_COLUMNS = ["pmid", "short", "authors", "title", "journal", "year", "volume", "issue", "pages", "doi", "pdb", "used_for"]
VARIANTS_PMID = "21089070"       # the laboratory series in sec14ph_patient_variants.csv

LEVEL_PLAIN = {                  # the file's evidence levels in plain words; the file's own value is kept in the data
    "structure_with_residues": "named residues in a crystal structure or mutant study",
    "structure_domain": "domain seen in a crystal structure",
    "biochemical_region": "region mapped by binding experiments",
    "indirect": "indirect, no region was mapped",
}
PARTNER_NAME = {"ras": "RAS", "spred1": "SPRED1"}
NOT_THIS = " and not for the change in this report"
NO_VALUE = {
    "outside": "no value: outside the part of the protein seen in the crystal structures",
    "not_visible": "no value: not visible in the crystal structures",
    "longer_form_only": "no value: this stretch exists only in the longer form of the protein",
    "no_value": "no value in the contact table",
    "no_table": "contact table not loaded",
}
STANDING_NOTE = ("These lines say where the position sits in published structures and binding studies. "
                 "They do not model the changed protein and they do not enter the class or the evidence codes.")

_TABLES = {}                     # tables given as text (web page) or loaded once from the default files


# ------------------------------------------------------------------------------------------- tables
def _text(source):
    """A path or the CSV text itself -> text. An absent file gives ''."""
    if isinstance(source, str) and ("\n" in source or not source.strip()):
        return source.strip() and source
    p = Path(source)
    return p.read_text(encoding="utf-8") if p.exists() else ""


def _num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def load_contacts(source=None):
    """{MANE residue: row} from the contact table. source: a path or the CSV text. Absent file: {}."""
    text = _text(CONTACTS if source is None else source)
    return {int(r["mane_residue"]): r for r in csv.DictReader(io.StringIO(text))} if text else {}


def _theme(row):
    text = (row["partner_or_ligand"] + " " + row["function"]).lower()
    if "spred1" in text:
        return "spred1"
    if any(w in text for w in ("lipid", "ptd", "phosphoinositide", "sec14")) or "sec14" in row["region_name"].lower():
        return "lipid"
    return "other"


def load_regions(source=None):
    """Rows of the region file, with whole numbers and a theme ('lipid', 'spred1' or 'other').

    The MANE columns of the file must agree with hgvs_tools; a file that does not is refused, because a
    region shifted by 21 residues would be worse than no region.
    """
    text = _text(REGIONS if source is None else source)
    rows = []
    for r in csv.DictReader(io.StringIO(text)) if text else []:
        r = dict(r)
        for k in ("start_classic", "end_classic", "start_mane", "end_mane"):
            r[k] = int(r[k])
        if (hgvs_tools.clin_to_mane_p(r["start_classic"]), hgvs_tools.clin_to_mane_p(r["end_classic"])) != (r["start_mane"], r["end_mane"]):
            raise ValueError(f"Region '{r['region_name']}': the classic and MANE numbers in the file do not agree.")
        r["theme"] = _theme(r)
        r["single_residue"] = r["start_classic"] == r["end_classic"]
        r["landmark"] = r["evidence_level"] == "structure_with_residues"
        rows.append(r)
    return rows


def load_variants(source=None):
    """Rows of the laboratory series of Sec14-PH patient variants (protein names in classic numbering)."""
    text = _text(VARIANTS if source is None else source)
    return [dict(r) for r in csv.DictReader(io.StringIO(text))] if text else []


def set_tables(contacts_csv_text, regions_csv_text, variants_csv_text=None):
    """For the web page: hand over the tables as text. Returns the number of rows in each."""
    _TABLES["contacts"] = load_contacts(contacts_csv_text) if contacts_csv_text else {}
    _TABLES["regions"] = load_regions(regions_csv_text) if regions_csv_text else []
    _TABLES["variants"] = load_variants(variants_csv_text) if variants_csv_text else []
    return {k: len(v) for k, v in _TABLES.items()}


def reset_tables():
    """Forget tables given by set_tables; the default files are read again on the next call."""
    _TABLES.clear()


def _table(name, given):
    if given is not None:
        return given
    if name not in _TABLES:
        _TABLES[name] = {"contacts": load_contacts, "regions": load_regions, "variants": load_variants}[name]()
    return _TABLES[name]


# ------------------------------------------------------------------------------------------ sources
def _source(pmid):
    for s in SOURCES:
        if s["pmid"] == str(pmid):
            return s
    return None


def _cite(pmid):
    s = _source(pmid)
    return f"{s['short']}, PMID {s['pmid']}" if s else f"PMID {pmid}"


def citation_text(source):
    s = source
    return (f"{s['authors']}. {s['title']} {s['journal']}. {s['year']};{s['volume']}({s['issue']}):{s['pages']}. "
            f"PMID {s['pmid']}. doi:{s['doi']}.")


def citations(pmids=None):
    """Full references. pmids=None gives all of them; otherwise only those asked for, in the standing order.

    Each item: {"pmid", "doi", "pdb": [entries], "used_for", "citation"}. The original public structures
    must be cited wherever this layer is used.
    """
    want = None if pmids is None else {str(p) for p in pmids}
    return [{"pmid": s["pmid"], "doi": s["doi"], "pdb": [x for x in s["pdb"].split("|") if x],
             "used_for": s["used_for"], "citation": citation_text(s)}
            for s in SOURCES if want is None or s["pmid"] in want]


def write_sources(path=SOURCES_FILE):
    """The same references as a table in data/annotations, for readers who do not open the code."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=SOURCE_COLUMNS + ["retrieved_from"], lineterminator="\n")
        w.writeheader()
        for s in SOURCES:
            w.writerow(dict(s, retrieved_from="PubMed, 2026-12-06"))
    return path


# ----------------------------------------------------------------------------------------- partners
def _entries(contacts, kind):
    """The structure entries that hold this partner, read from the table itself."""
    return sorted({r[f"{kind}_source"].split(":")[0] for r in contacts.values() if r.get(f"{kind}_source")})


def _partner(kind, pos, contacts):
    blank = {"status": "no_table", "distance": None, "structure": None, "chains": None, "pmid": None}
    if not contacts:
        return blank
    row = contacts.get(pos)
    if row is None:
        lo, hi = min(contacts), max(contacts)
        if lo < pos < hi and hgvs_tools.mane_to_clin_p(pos) is None:
            status = "longer_form_only"
        elif lo <= pos <= hi:
            status = "not_visible"
        else:
            status = "outside"
        return dict(blank, status=status)
    d = _num(row.get(f"{kind}_min_dist"))
    if d is None:
        return dict(blank, status="no_value")
    status = "contact" if row.get(f"{kind}_contact") == "1" else "near" if row.get(f"{kind}_near") == "1" else "not_near"
    entry, _, chains = (row.get(f"{kind}_source") or "").partition(":")
    return {"status": status, "distance": d, "structure": entry, "chains": chains,
            "pmid": COMPLEX_STRUCTURES.get(entry, {}).get("pmid")}


def _structure_words(entry):
    s = COMPLEX_STRUCTURES.get(entry)
    return f"the crystal structure {entry} ({s['holds']})" if s else f"the crystal structure {entry}"


def _partner_sentence(kind, p, contacts, who="The normal amino acid at this position"):
    name, d, entry = PARTNER_NAME[kind], p["distance"], p["structure"]
    n = len(_entries(contacts, kind))
    among = f"the smallest distance among the {n} structures that hold {name}"
    src = f"Source: {_cite(p['pmid'])}." if p["pmid"] else f"Source: structure {entry}."
    if p["status"] == "contact":
        return (f"{who} touches {name} in {_structure_words(entry)}: the closest atoms are {d:.1f} angstrom "
                f"apart, {among}. {src}")
    if p["status"] == "near":
        return (f"{who} is close to {name} without touching it: {d:.1f} angstrom at the closest, in "
                f"{_structure_words(entry)}. Touching is counted at {CONTACT:g} angstrom or less, close at {NEAR:g} or less. {src}")
    return (f"{who} is not near {name} in the crystal structures: {d:.1f} angstrom at the closest, "
            f"in structure {entry}. {src}")


def _complex_sources(contacts):
    pmids = []
    for kind in ("ras", "spred1"):
        for e in _entries(contacts, kind):
            pm = COMPLEX_STRUCTURES.get(e, {}).get("pmid")
            if pm and pm not in pmids:
                pmids.append(pm)
    return pmids


def _no_value_sentence(status, contacts):
    lo, hi = min(contacts), max(contacts)
    src = "Sources: " + "; ".join(_cite(p) for p in _complex_sources(contacts)) + "."
    if status == "outside":
        return (f"RAS and SPRED1: no value. The crystal structures with RAS and SPRED1 show residues {lo} to {hi} "
                f"only, and this position lies outside them. That is no evidence for or against a contact. {src}")
    if status == "not_visible":
        return ("RAS and SPRED1: no value. This position lies inside the crystallised part of the protein but is not "
                f"visible in any of the structures, usually a sign of a flexible stretch. {src}")
    return (f"RAS and SPRED1: no value. This position belongs to the {hgvs_tools.P_SHIFT} amino acids that only the "
            f"longer form of the protein has; the crystals were made from the shorter form. {src}")


# ------------------------------------------------------------------------------------------ regions
def _regions_at(classic, regions):
    if classic is None:
        return []
    return [dict(r) for r in regions if r["start_classic"] <= classic <= r["end_classic"]]


def _region_sentences(r, span=False):
    """One or two sourced lines for a region row. Rows of the 'indirect' level get no line (data only)."""
    if r["evidence_level"] == "indirect":
        return []
    role = f"{r['function']}; partner or ligand: {r['partner_or_ligand']}"
    src = f"Evidence: {r['method']}. Source: {_cite(r['pmid'])}."
    if r["single_residue"]:
        verb = "The change includes" if span else "This position is"
        out = [f"{verb} the residue listed as '{r['region_name']}' (classic numbering). Role given for it: {role}. {src}"]
        if r["note"]:
            out.append(f"Published at this residue, for the variant or mutant named there{NOT_THIS}: {r['note']} "
                       f"Source: {_cite(r['pmid'])}.")
        return out
    verb = "The change overlaps" if span else "This position lies in"
    out = [f"{verb} the {r['region_name']}, classic residues {r['start_classic']} to {r['end_classic']}. "
           f"Role given for the region: {role}. {src}"]
    if "DERIVED" in r["note"]:
        out.append(f"The range of the {r['region_name']} is derived from the boundaries of the laboratory "
                   f"constructs; the paper prints no single range. Source: {_cite(r['pmid'])}.")
    return out


def _published(printed, variants):
    """Rows of the laboratory series whose protein name, as printed, is exactly this change."""
    return [dict(v) for v in variants if printed and v["protein_change_as_printed"] == printed]


def _published_sentence(v):
    parts = []
    if v["soluble_and_folded"] and not v["soluble_and_folded"].startswith("no entry"):
        parts.append(f"soluble and folded: {v['soluble_and_folded']}")
    if v["melting_temperature"] and not v["melting_temperature"].startswith("no entry"):
        parts.append(f"melting temperature: {v['melting_temperature']}")
    if v["crystal_structure"]:
        parts.append(f"crystal structure {v['crystal_structure']}")
    if v["neurofibromin_in_patient_cells"]:
        parts.append(f"neurofibromin in patient cells: {v['neurofibromin_in_patient_cells']}")
    body = "; ".join(parts) if parts else "the table as retrieved has no laboratory result for it"
    note = f" Note: {v['note']}" if v["note"] else ""
    return (f"This exact change ({v['protein_change_as_printed']}, classic numbering) is in a published laboratory "
            f"series of patient variants of the isolated Sec14-PH module: {body}.{note} Source: {_cite(VARIANTS_PMID)}.")


def _add_published(out, printed, variants):
    out["published_variants"] = _published(printed, variants)
    if out["published_variants"]:
        out["sentences"][:] = [x.replace(NOT_THIS, "") for x in out["sentences"]]
        out["sentences"].extend(_published_sentence(v) for v in out["published_variants"])


# ----------------------------------------------------------------------------------------- describe
def _finish(out, contacts):
    """Flags, cautions and sources that follow from what was found."""
    f, regs = out["flags"], out["regions"]
    lipid = [r for r in regs if r["theme"] == "lipid" and r["evidence_level"] != "indirect"]
    spred = [r for r in regs if r["theme"] == "spred1"]
    if lipid:
        f.append("lipid_module")
    if any(r["landmark"] and r["theme"] == "lipid" for r in regs):
        f.append("lipid_landmark")
    if any(r["evidence_level"] != "indirect" for r in spred):
        f.append("spred1_region")
        if any(r["single_residue"] for r in spred):
            f.append("spred1_route_residue")
    elif spred:
        f.append("spred1_construct_only")
    if out["published_variants"]:
        f.append("published_variant")
    touching = [k for k in ("ras", "spred1") if out[k]["status"] in ("contact", "near")]
    c = out["cautions"]
    if touching:
        entries = ", ".join(sorted({e for k in ("ras", "spred1") for e in _entries(contacts, k)}))
        c.append("A contact says where the change sits, not what the change does. The structures hold RAS with a GTP "
                 f"analogue, not the transition state, so the catalytic arginine may not be fully inserted (structures {entries}).")
    if lipid:
        c.append("Lying in the lipid-binding module is not evidence that lipid binding is changed: the purified patient "
                 f"variants studied kept their bound lipid ({_cite(VARIANTS_PMID)}). No retrieved source shows this module "
                 "anchoring the protein to the membrane.")
    if "spred1_region" in f:
        c.append("Lying in a region that SPRED1 needs is not evidence that SPRED1 binding or membrane recruitment is changed.")
    pmids = []
    for k in ("ras", "spred1"):
        if out[k].get("pmid"):
            pmids.append(out[k]["pmid"])
        for res in out[k].get("residues", []):
            pmids.append(res["pmid"])
    if out["ras"]["status"] in ("outside", "not_visible", "longer_form_only"):
        pmids += _complex_sources(contacts)
    pmids += [r["pmid"] for r in regs if r["evidence_level"] != "indirect"] + out.get("map_sources", [])
    if lipid or out["published_variants"]:
        pmids.append(VARIANTS_PMID)
    out["sources"] = [s["pmid"] for s in SOURCES if s["pmid"] in set(pmids)]
    # worth showing: a distance to a partner, or a mapped region other than the whole laboratory construct
    out["has_information"] = (any(r["evidence_level"] != "indirect" for r in regs)
                              or any(out[k]["distance"] is not None for k in ("ras", "spred1")))
    return out


def describe(mane_pos, ref_aa=None, alt_aa=None, contacts=None, regions=None, variants=None):
    """Context for one position. mane_pos: MANE residue number. ref_aa, alt_aa: one-letter codes, or None;
    alt_aa '-' means the residue is deleted. Tables default to the project files (or to set_tables).
    Returns None when no position is given."""
    if mane_pos in (None, ""):
        return None
    contacts, regions, variants = _table("contacts", contacts), _table("regions", regions), _table("variants", variants)
    pos = int(mane_pos)
    classic = hgvs_tools.mane_to_clin_p(pos)
    row = contacts.get(pos)
    out = {"mane_residue": pos, "mane_end": pos, "span": False, "classic_residue": classic,
           "residue_in_structures": row["residue"] if row else None, "reference_matches": None,
           "ras": _partner("ras", pos, contacts), "spred1": _partner("spred1", pos, contacts),
           "regions": _regions_at(classic, regions), "landmarks": [], "published_variants": [],
           "flags": [], "sentences": [], "cautions": [], "sources": [], "has_information": False}
    s, f = out["sentences"], out["flags"]
    if row and ref_aa:
        out["reference_matches"] = THREE.get(row["residue"], "?") == ref_aa
        if not out["reference_matches"]:
            f.append("reference_mismatch")
            out["cautions"].append(f"The crystal structures show {row['residue']} at this position, which differs from the "
                                   "amino acid given. Check which numbering the position is written in.")
    status = out["ras"]["status"]
    if status in ("outside", "not_visible", "longer_form_only"):
        f.append({"outside": "outside_complex_structures", "not_visible": "not_visible_in_complex_structures",
                  "longer_form_only": "longer_form_only"}[status])
        s.append(_no_value_sentence(status, contacts))
    else:
        for kind in ("ras", "spred1"):
            p = out[kind]
            if p["status"] in ("contact", "near", "not_near"):
                f.append(f"{kind}_{p['status']}")
                who = f"{row['residue'].capitalize()}{pos}, the normal amino acid at this position,"
                s.append(_partner_sentence(kind, p, contacts, who))
    if classic is None and regions:
        out["map_sources"] = sorted({r["pmid"] for r in regions})
        s.append("The published maps of the lipid module and of the SPRED1 route use the shorter form of the protein, "
                 f"which does not contain this position. Sources: {'; '.join(_cite(p) for p in out['map_sources'])}.")
    for r in out["regions"]:
        s.extend(_region_sentences(r))
        if r["landmark"]:
            out["landmarks"].append(r["region_name"])
    if classic is not None and ref_aa and alt_aa:
        printed = f"p.{ref_aa}{classic}del" if alt_aa in ("-", "del") else f"p.{ref_aa}{classic}{alt_aa}"
        _add_published(out, printed, variants)
    return _finish(out, contacts)


def describe_span(mane_start, mane_end, contacts=None, regions=None, variants=None):
    """Context for an in-frame change that covers several residues (MANE numbers, both ends included)."""
    contacts, regions, variants = _table("contacts", contacts), _table("regions", regions), _table("variants", variants)
    a, b = sorted((int(mane_start), int(mane_end)))
    if a == b:
        return describe(a, contacts=contacts, regions=regions, variants=variants)
    per = [describe(p, contacts=contacts, regions=regions, variants=[]) for p in range(a, b + 1)]
    out = {"mane_residue": a, "mane_end": b, "span": True, "classic_residue": per[0]["classic_residue"],
           "classic_end": per[-1]["classic_residue"], "residue_in_structures": None, "reference_matches": None,
           "regions": [], "landmarks": [], "published_variants": [], "flags": [], "sentences": [], "cautions": [],
           "sources": [], "has_information": False}
    s, f = out["sentences"], out["flags"]
    rank = {"contact": 0, "near": 1, "not_near": 2}
    any_value = False
    for kind in ("ras", "spred1"):
        name = PARTNER_NAME[kind]
        got = [(d, d[kind]) for d in per if d[kind]["status"] in rank]
        if not got:
            out[kind] = dict(per[0][kind], residues=[])
            continue
        any_value = True
        best = min(got, key=lambda x: (rank[x[1]["status"]], x[1]["distance"]))[1]
        hits = [{"mane_residue": d["mane_residue"], "residue": d["residue_in_structures"], "status": p["status"],
                 "distance": p["distance"], "structure": p["structure"], "pmid": p["pmid"]}
                for d, p in got if p["status"] in ("contact", "near")]
        out[kind] = dict(best, residues=hits)
        f.append(f"{kind}_{best['status']}")
        touch = [h for h in hits if h["status"] == "contact"]
        close = [h for h in hits if h["status"] == "near"]
        cites = "; ".join(_cite(p) for p in sorted({h["pmid"] for h in hits if h["pmid"]} or {best["pmid"]}))
        if touch or close:
            def listing(items):
                return ", ".join(f"{h['residue'].capitalize()}{h['mane_residue']} ({h['distance']:.1f} angstrom, {h['structure']})" for h in items)
            line = f"Of the residues changed ({a} to {b}), "
            line += f"these touch {name} in a crystal structure: {listing(touch)}" if touch else f"none touches {name}"
            if close:
                line += f"; close without touching: {listing(close)}"
            s.append(f"{line}. {'Sources' if ';' in cites else 'Source'}: {cites}.")
        else:
            s.append(f"None of the residues changed ({a} to {b}) is near {name} in the crystal structures: "
                     f"{best['distance']:.1f} angstrom at the closest, in structure {best['structure']}. Source: {cites}.")
    if not any_value and contacts:
        statuses = {d["ras"]["status"] for d in per}
        status = "outside" if statuses == {"outside"} else "longer_form_only" if statuses == {"longer_form_only"} else "not_visible"
        f.append({"outside": "outside_complex_structures", "not_visible": "not_visible_in_complex_structures",
                  "longer_form_only": "longer_form_only"}[status])
        s.append(_no_value_sentence(status, contacts).replace("this position lies outside them", "the change lies outside them")
                 .replace("This position lies inside", "The change lies inside").replace("This position belongs", "The change belongs"))
    seen = set()
    for d in per:
        for r in d["regions"]:
            if r["region_name"] not in seen:
                seen.add(r["region_name"])
                out["regions"].append(r)
                s.extend(_region_sentences(r, span=True))
                if r["landmark"]:
                    out["landmarks"].append(r["region_name"])
    return _finish(out, contacts)


def classic_one_letter(hgvs_p_mane):
    """'p.Ile1679_Tyr1680del' (MANE, three-letter) -> 'p.I1658_Y1659del' (classic, one-letter), the way the
    laboratory papers print protein names. None when the name cannot be converted."""
    s = (hgvs_p_mane or "").strip().replace("(", "").replace(")", "")
    if not s.startswith("p.") or re.search(r"fs|Ter|\*|=|\?|ext", s):
        return None
    bad = []

    def numbered(m):
        classic = hgvs_tools.mane_to_clin_p(int(m.group(2)))
        if m.group(1) not in ONE or classic is None:
            bad.append(m.group(0))
            return m.group(0)
        return f"{ONE[m.group(1)]}{classic}"

    body = re.sub(r"([A-Z][a-z]{2})(\d+)", numbered, s[2:])
    body = re.sub(r"[A-Z][a-z]{2}", lambda m: ONE.get(m.group(0), m.group(0)), body)     # inserted residues
    ok = re.fullmatch(r"[A-Z]\d+[A-Z]|[A-Z]\d+(?:_[A-Z]\d+)?(?:del|dup|ins[A-Z]+|delins[A-Z]+)", body)
    return "p." + body if ok and not bad else None


def describe_protein_change(hgvs_p_mane, contacts=None, regions=None, variants=None):
    """Context for a MANE protein name as the lookup returns it ('p.Arg1276Gln', 'p.Lys1771del',
    'p.Ile1679_Tyr1680del'). None for names that change no single stretch of residues in place
    (stops, frameshifts, unchanged protein, unknown)."""
    s = (hgvs_p_mane or "").strip().replace("(", "").replace(")", "")
    if not s.startswith("p.") or re.search(r"fs|Ter|\*|=|\?|ext", s):
        return None
    s = s[2:]
    variants_t = _table("variants", variants)
    m = re.fullmatch(r"([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})", s)
    if m and m.group(1) in ONE and m.group(3) in ONE:
        return describe(int(m.group(2)), ONE[m.group(1)], ONE[m.group(3)], contacts, regions, variants_t)
    m = re.fullmatch(r"([A-Z][a-z]{2})(\d+)del", s)
    if m and m.group(1) in ONE:
        return describe(int(m.group(2)), ONE[m.group(1)], "-", contacts, regions, variants_t)
    m = re.fullmatch(r"([A-Z][a-z]{2})(\d+)(?:_([A-Z][a-z]{2})(\d+))?(del|dup|ins|delins)([A-Za-z]*)", s)
    if not m:
        return None
    start, end = int(m.group(2)), int(m.group(4) or m.group(2))
    if start == end:
        out = describe(start, ONE.get(m.group(1)), None, contacts, regions, variants_t)
    else:
        out = describe_span(start, end, contacts, regions, variants_t)
    _add_published(out, classic_one_letter(hgvs_p_mane), variants_t)
    if out["published_variants"]:
        if "published_variant" not in out["flags"]:
            out["flags"].append("published_variant")
        if VARIANTS_PMID not in out["sources"]:
            out["sources"] = [x["pmid"] for x in SOURCES if x["pmid"] in set(out["sources"]) | {VARIANTS_PMID}]
    return out


# ------------------------------------------------------------------------------------------- render
def _cell(kind, p):
    if p["status"] in NO_VALUE:
        return NO_VALUE[p["status"]]
    word = {"contact": "touches", "near": "close, not touching", "not_near": "not near"}[p["status"]]
    return f"{word}: {p['distance']:.1f} angstrom at the closest (structure {p['structure']})"


def _lead(info):
    f = set(info["flags"])
    what = "The change" if info.get("span") else "This position"
    parts = []
    for kind in ("ras", "spred1"):
        if f"{kind}_contact" in f:
            parts.append(f"touches {PARTNER_NAME[kind]} in a crystal structure")
        elif f"{kind}_near" in f:
            parts.append(f"is close to {PARTNER_NAME[kind]} in a crystal structure")
    if "lipid_module" in f:
        parts.append("lies in the lipid-binding module")
    if "spred1_region" in f:
        parts.append("lies in a region that SPRED1 needs for binding")
    if parts:
        return f"{what} " + (parts[0] if len(parts) == 1 else ", ".join(parts[:-1]) + " and " + parts[-1]) + "."
    if any(info[k]["distance"] is not None for k in ("ras", "spred1")):
        return f"{what} is not near RAS or SPRED1 in the crystal structures and is outside the mapped lipid and SPRED1 regions."
    return f"No published partner structure or region map gives a value for this {'change' if info.get('span') else 'position'}."


def section(info):
    """The layer as one report section: {"title", "lead", "rows", "notes"}, ready for report.render_html."""
    rows = [("RAS", _cell("ras", info["ras"])), ("SPRED1", _cell("spred1", info["spred1"]))]
    lipid = [r["region_name"] for r in info["regions"] if r["theme"] == "lipid" and r["evidence_level"] != "indirect"]
    spred = [r["region_name"] for r in info["regions"] if r["theme"] == "spred1" and r["evidence_level"] != "indirect"]
    if lipid:
        rows.append(("Lipid-binding module", "; ".join(lipid)))
    if spred:
        rows.append(("SPRED1 route", "; ".join(spred)))
    classic = info["classic_residue"]
    if classic is not None and classic != info["mane_residue"]:
        rows.append(("Number in the classic protein", str(classic) + (f" to {info['classic_end']}" if info.get("span") and info.get("classic_end") else "")))
    return {"title": TITLE, "lead": _lead(info), "rows": rows,
            "notes": list(info["sentences"]) + list(info["cautions"]) + [STANDING_NOTE]}


def render_html(info):
    """A small HTML fragment in the style of the report sections (class names from report.STYLE)."""
    e, s = html.escape, section(info)
    out = [f'<section class="nf-sec"><h3>{e(s["title"])}</h3>', f"<p>{e(s['lead'])}</p>",
           "<table>" + "".join(f'<tr><th scope="row">{e(str(k))}</th><td>{e(str(v))}</td></tr>' for k, v in s["rows"]) + "</table>",
           "<ul>" + "".join(f"<li>{e(n)}</li>" for n in s["notes"]) + "</ul>", "</section>"]
    return "\n".join(out)


def render_text(info):
    s = section(info)
    return "\n".join([f"== {s['title']} ==", s["lead"]] + [f"  {k}: {v}" for k, v in s["rows"]] + [f"  - {n}" for n in s["notes"]])


# ----------------------------------------------------------------------------------------- resource
RESOURCE_COLUMNS = ["mane_residue", "classic_residue", "residue", "ras_status", "ras_min_dist", "ras_structure",
                    "spred1_status", "spred1_min_dist", "spred1_structure", "regions", "evidence_levels",
                    "region_pmids", "lipid_module", "lipid_landmark", "spred1_region", "flags"]


def resource_rows(contacts=None, regions=None):
    """One row per MANE residue that has a distance to a partner or lies in a mapped region."""
    contacts, regions = _table("contacts", contacts), _table("regions", regions)
    positions = set(contacts)
    for r in regions:
        positions.update(hgvs_tools.clin_to_mane_p(c) for c in range(r["start_classic"], r["end_classic"] + 1))
    rows = []
    for pos in sorted(positions):
        d = describe(pos, contacts=contacts, regions=regions, variants=[])
        if not d["regions"] and all(d[k]["distance"] is None for k in ("ras", "spred1")):
            continue
        dist = lambda p: "" if p["distance"] is None else f"{p['distance']:.2f}"      # noqa: E731
        rows.append({
            "mane_residue": pos, "classic_residue": "" if d["classic_residue"] is None else d["classic_residue"],
            "residue": d["residue_in_structures"] or "",
            "ras_status": d["ras"]["status"], "ras_min_dist": dist(d["ras"]), "ras_structure": d["ras"]["structure"] or "",
            "spred1_status": d["spred1"]["status"], "spred1_min_dist": dist(d["spred1"]), "spred1_structure": d["spred1"]["structure"] or "",
            "regions": "|".join(r["region_name"] for r in d["regions"]),
            "evidence_levels": "|".join(r["evidence_level"] for r in d["regions"]),
            "region_pmids": "|".join(r["pmid"] for r in d["regions"]),
            "lipid_module": int("lipid_module" in d["flags"]), "lipid_landmark": int("lipid_landmark" in d["flags"]),
            "spred1_region": int("spred1_region" in d["flags"]), "flags": "|".join(d["flags"]),
        })
    return rows


def write_resource(path=RESOURCE, contacts=None, regions=None):
    """Writes src/nf1study/resources/partner_context.csv from the two tables. Never edited by hand."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    rows = resource_rows(contacts, regions)
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=RESOURCE_COLUMNS, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    return path, len(rows)


if __name__ == "__main__":
    p, n = write_resource()
    print(f"wrote {p}: {n} residues")
    print(f"wrote {write_sources()}: {len(SOURCES)} references")
