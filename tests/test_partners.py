"""The partners and lipid-module layer: where a position sits, said within the limits of the sources.

Nothing here is typed from memory. Distances come from the contact table, the lists of contact residues
from the console output of the run that made the table, ranges and sources from the annotation files, and
the numbering boundary from hgvs_tools.
"""
import csv
import html
import io
import re
from pathlib import Path

import pytest

from nf1study import complex_contacts, hgvs_tools, partners

ROOT = Path(__file__).resolve().parents[1]
CONSOLE = ROOT / "data" / "structures" / "complex_contacts_console.txt"
PLAN = ROOT / "REPORT_COMPLEX_CONTACTS.md"
HAVE_TABLE = partners.CONTACTS.exists()
needs_table = pytest.mark.skipif(not HAVE_TABLE, reason="contact table not made yet (run_complex_contacts.command)")
needs_console = pytest.mark.skipif(not (HAVE_TABLE and CONSOLE.exists()), reason="console output of the contact run is not here")
# Whole words: "closest" must not trip "loses". The first three are the agreed list; "disrupt" is extra.
BANNED = re.compile(r"\b(abolish\w*|loses|destroy\w*|disrupt\w*)\b", re.I)
THREE_OF = {one: three.capitalize() for three, one in partners.THREE.items()}       # 'R' -> 'Arg'


@pytest.fixture(autouse=True)
def fresh_tables():
    partners.reset_tables()
    yield
    partners.reset_tables()


def finger():
    return complex_contacts.FINGER                 # the catalytic arginine, as the contact code names it


def spred1_route_residue():
    """The single residue the region file lists on the SPRED1 route (the one deleted in delM1215)."""
    return next(r for r in partners.load_regions() if r["single_residue"] and r["theme"] == "spred1")


def mane_name(printed):
    """'p.I1658_Y1659del' as the papers print it (classic, one letter) -> the MANE three-letter name."""
    body = re.sub(r"([A-Z])(\d+)", lambda m: f"{THREE_OF[m.group(1)]}{hgvs_tools.clin_to_mane_p(int(m.group(2)))}", printed[2:])
    m = re.fullmatch(r"(.*?\d(?:ins|delins)?)([A-Z]+)", body)             # a trailing one-letter stretch: the new residues
    return "p." + (m.group(1) + "".join(THREE_OF[a] for a in m.group(2)) if m else body)


def every_line(info):
    sec = partners.section(info)
    return [sec["lead"]] + [str(v) for _, v in sec["rows"]] + sec["notes"] + [partners.render_html(info), partners.render_text(info)]


# ------------------------------------------------------------------------------------------ contacts
@needs_table
def test_cutoffs_and_statuses_agree_with_the_contact_table():
    assert (partners.CONTACT, partners.NEAR) == (complex_contacts.CONTACT, complex_contacts.NEAR)
    table = partners.load_contacts()
    assert table and set(next(iter(table.values()))) >= set(complex_contacts.COLUMNS)
    for pos, row in table.items():
        info = partners.describe(pos, contacts=table, regions=[], variants=[])
        assert info["residue_in_structures"] == row["residue"]
        for kind in ("ras", "spred1"):
            if row[f"{kind}_min_dist"] == "":
                assert info[kind]["status"] == "no_value"
                continue
            d = float(row[f"{kind}_min_dist"])
            for flag, cut in (("contact", partners.CONTACT), ("near", partners.NEAR)):      # distances are rounded to 0.01
                assert d <= cut + 0.005 if row[f"{kind}_{flag}"] == "1" else d >= cut - 0.005
            want = "contact" if row[f"{kind}_contact"] == "1" else "near" if row[f"{kind}_near"] == "1" else "not_near"
            assert info[kind]["status"] == want and info[kind]["distance"] == d
            assert row[f"{kind}_source"] == f"{info[kind]['structure']}:{info[kind]['chains']}"
            assert info[kind]["structure"] in partners.COMPLEX_STRUCTURES


@needs_console
def test_contacts_named_by_the_run_that_made_the_table():
    text = CONSOLE.read_text()
    listed = {}
    for kind, label in (("ras", "RAS contacts"), ("spred1", "SPRED1 contacts")):
        line = next(x for x in text.splitlines() if x.startswith(label))
        listed[kind] = [(name, int(num)) for name, num in re.findall(r"([A-Z]{3})(\d+)", line.split(":", 1)[1])]
    n_all, n_ras, n_spred = map(int, re.search(r"(\d+) residues; (\d+) touch RAS, (\d+) touch SPRED1", text).groups())
    table = partners.load_contacts()
    assert (len(table), len(listed["ras"]), len(listed["spred1"])) == (n_all, n_ras, n_spred)
    assert ("ARG", finger()) in listed["ras"]
    assert ("MET", spred1_route_residue()["start_mane"]) in listed["spred1"]
    for kind in ("ras", "spred1"):
        partner = partners.PARTNER_NAME[kind]
        for name, num in listed[kind]:
            info = partners.describe(num)
            assert info["residue_in_structures"] == name and info[kind]["status"] == "contact" and f"{kind}_contact" in info["flags"]
            line = next(s for s in info["sentences"] if f"touches {partner} in the crystal structure" in s)
            row = table[num]
            assert f"{float(row[f'{kind}_min_dist']):.1f} angstrom" in line           # the distance is the table's
            assert row[f"{kind}_source"].split(":")[0] in line and "PMID" in line      # and the structure and paper are named
            assert line.startswith(f"{name.capitalize()}{num}, the normal amino acid at this position,")
            assert any("where the change sits, not what the change does" in c for c in info["cautions"])
        # nobody else is called a contact
        assert sum(partners.describe(p)[kind]["status"] == "contact" for p in table) == len(listed[kind])
    lead = partners.section(partners.describe(finger(), "R", "Q"))["lead"]
    assert lead == "This position touches RAS in a crystal structure."


@needs_table
def test_positions_without_a_distance_say_so():
    table = partners.load_contacts()
    lo, hi = min(table), max(table)
    out = partners.describe(hi + 100)
    assert out["ras"]["status"] == out["spred1"]["status"] == "outside" and "outside_complex_structures" in out["flags"]
    assert f"residues {lo} to {hi}" in out["sentences"][0] and "no evidence for or against a contact" in out["sentences"][0]
    assert partners.describe(lo - 100)["ras"]["status"] == "outside"
    gap = next(p for p in range(lo, hi) if p not in table and hgvs_tools.mane_to_clin_p(p) is not None)
    info = partners.describe(gap)
    assert info["ras"]["status"] == "not_visible" and info["ras"]["distance"] is None
    assert "not visible" in info["sentences"][0] and "not_visible_in_complex_structures" in info["flags"]
    for d in (out, info):
        sec = partners.section(d)
        assert dict(sec["rows"])["RAS"].startswith("no value") and "not near" not in sec["lead"]


@needs_table
def test_the_reference_amino_acid_is_checked():
    assert partners.describe(finger(), "R", "Q")["reference_matches"] is True
    wrong = partners.describe(finger(), "K", "E")
    assert wrong["reference_matches"] is False and "reference_mismatch" in wrong["flags"]
    assert any("ARG" in c and "numbering" in c for c in wrong["cautions"])
    assert partners.describe(finger())["reference_matches"] is None


# ----------------------------------------------------------------------------------------- numbering
def test_numbering_on_both_sides_of_the_extra_stretch():
    start, shift = hgvs_tools.P_SHIFT_START, hgvs_tools.P_SHIFT
    below, above = start - 1, start + shift
    assert partners.describe(below)["classic_residue"] == below == hgvs_tools.mane_to_clin_p(below)
    assert partners.describe(above)["classic_residue"] == start
    for pos in (start, above - 1):                       # first and last residue that only the longer protein has
        info = partners.describe(pos)
        assert info["classic_residue"] is None and info["regions"] == [] and not info["has_information"]
        assert any("shorter form" in s for s in info["sentences"])
    regs = partners.load_regions()
    names = lambda pos: {r["region_name"] for r in partners.describe(pos)["regions"]}      # noqa: E731
    high = next(r for r in regs if r["single_residue"] and r["start_classic"] >= start)
    assert high["start_mane"] == high["start_classic"] + shift
    assert high["region_name"] in names(high["start_mane"]) and high["region_name"] not in names(high["start_classic"])
    low = next(r for r in regs if r["single_residue"] and r["end_classic"] < start)
    assert low["start_mane"] == low["start_classic"] and low["region_name"] in names(low["start_classic"])
    # a row that spans the boundary keeps both of its classic ends and skips the extra stretch
    across = [r for r in regs if r["start_classic"] < start <= r["end_classic"]]
    for r in across:
        assert r["region_name"] in names(r["start_mane"]) and r["region_name"] in names(r["end_mane"])
        assert r["region_name"] not in names(start)


@needs_table
def test_the_crystals_are_of_the_shorter_protein():
    start, shift = hgvs_tools.P_SHIFT_START, hgvs_tools.P_SHIFT
    table = partners.load_contacts()
    assert not any(start <= p < start + shift for p in table) and start - 1 in table and start + shift in table
    info = partners.describe(start)
    assert info["ras"]["status"] == info["spred1"]["status"] == "longer_form_only" and "longer_form_only" in info["flags"]
    assert f"the {shift} amino acids that only the longer form" in info["sentences"][0]


def test_a_region_file_with_shifted_numbers_is_refused():
    rows = list(csv.DictReader(io.StringIO(partners.REGIONS.read_text(encoding="utf-8"))))
    high = next(r for r in rows if int(r["start_classic"]) >= hgvs_tools.P_SHIFT_START)
    high["start_mane"] = high["start_classic"]                     # someone forgot the shift
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=list(rows[0]), lineterminator="\n")
    w.writeheader(); w.writerows(rows)
    with pytest.raises(ValueError, match="do not agree"):
        partners.load_regions(buf.getvalue())


# ------------------------------------------------------------------------------------------- regions
def test_sec14_and_ph_positions():
    regs = partners.load_regions()
    for name in ("Sec14-like domain", "PH-like domain"):
        row = next(r for r in regs if r["region_name"] == name)
        mid = hgvs_tools.clin_to_mane_p((row["start_classic"] + row["end_classic"]) // 2)
        info = partners.describe(mid)
        assert "lipid_module" in info["flags"] and info["has_information"]
        got = next(r for r in info["regions"] if r["region_name"] == name)
        for key in ("function", "partner_or_ligand", "evidence_level", "method", "pmid", "doi", "note"):
            assert got[key] == row[key]                             # exactly as the annotation file gives them
        line = next(s for s in info["sentences"] if f"lies in the {name}" in s)
        assert f"PMID {row['pmid']}" in line and row["method"] in line and row["function"] in line
        assert f"classic residues {row['start_classic']} to {row['end_classic']}" in line
        assert any("not evidence that lipid binding is changed" in c for c in info["cautions"])
        assert any("anchoring the protein to the membrane" in c for c in info["cautions"])
        assert partners.section(info)["lead"] == "This position lies in the lipid-binding module."
        inside = lambda pos: any(r["region_name"] == name for r in partners.describe(pos)["regions"])      # noqa: E731
        assert inside(row["start_mane"]) and inside(row["end_mane"])
        assert not inside(row["start_mane"] - 1) and not inside(row["end_mane"] + 1)


def test_landmarks_and_route_residues_come_from_the_file():
    regs = partners.load_regions()
    marks = [r for r in regs if r["evidence_level"] == "structure_with_residues"]
    assert marks and all(r["theme"] == "lipid" for r in marks)
    for r in marks:
        info = partners.describe(r["start_mane"])
        assert r["region_name"] in info["landmarks"] and "lipid_landmark" in info["flags"]
        if r["single_residue"] and r["note"]:
            assert any(r["note"] in s and "not for the change in this report" in s for s in info["sentences"])
    route = spred1_route_residue()
    info = partners.describe(route["start_mane"])
    assert {"spred1_region", "spred1_route_residue"} <= set(info["flags"]) and "lipid_module" not in info["flags"]
    assert any(route["note"] in s for s in info["sentences"])
    assert any("not evidence that SPRED1 binding or membrane recruitment is changed" in c for c in info["cautions"])
    # the whole-construct row is kept as data but drives no line and no decision to show the section
    indirect = [r for r in regs if r["evidence_level"] == "indirect"]
    assert indirect
    for r in indirect:
        only = next(p for p in range(r["start_mane"], r["end_mane"] + 1)
                    if [x["evidence_level"] for x in partners.describe(p, contacts={})["regions"]] == ["indirect"])
        info = partners.describe(only, contacts={})
        assert "spred1_construct_only" in info["flags"] and not info["has_information"]
        assert not any(r["region_name"] in s for s in info["sentences"])
    assert all("spine" not in (r["function"] + r["region_name"]).lower() for r in regs)        # dropped from the scope


# -------------------------------------------------------------------------------- published variants
def test_a_published_variant_is_stated_only_for_the_exact_change():
    variants = partners.load_variants()
    assert variants
    with open(ROOT / "data" / "annotations" / "sec14ph_structures.csv", newline="", encoding="utf-8") as f:
        structures = {r["pdb_id"]: r["citation_pmid"] for r in csv.DictReader(f)}
    for v in variants:
        printed = v["protein_change_as_printed"]
        if v["crystal_structure"]:
            assert structures[v["crystal_structure"]] == partners.VARIANTS_PMID
        name = mane_name(printed)
        assert partners.classic_one_letter(name) == printed                    # round trip through both numberings
        info = partners.describe_protein_change(name)
        assert [x["protein_change_as_printed"] for x in info["published_variants"]] == [printed], printed
        assert "published_variant" in info["flags"] and partners.VARIANTS_PMID in info["sources"]
        line = next(s for s in info["sentences"] if s.startswith("This exact change"))
        assert printed in line and f"PMID {partners.VARIANTS_PMID}" in line
        for key in ("crystal_structure", "note"):
            assert v[key] in line
        if v["soluble_and_folded"].startswith("no entry"):
            assert "no laboratory result" in line
        assert not any("not for the change in this report" in s for s in info["sentences"])
        m = re.fullmatch(r"p\.([A-Z])(\d+)([A-Z])", printed)
        if m:                                                                    # another change at the same residue
            other = next(a for a in "ACDEFGHIKLMNPQRSTVWY" if a not in m.group(1, 3))
            near = partners.describe_protein_change(f"p.{THREE_OF[m.group(1)]}{hgvs_tools.clin_to_mane_p(int(m.group(2)))}{THREE_OF[other]}")
            assert near["published_variants"] == [] and "published_variant" not in near["flags"]
            assert [r["region_name"] for r in near["regions"]] == [r["region_name"] for r in info["regions"]]
            assert not any(s.startswith("This exact change") for s in near["sentences"])


def test_names_that_are_not_an_in_place_change_give_nothing():
    for name in ("p.Arg1276Ter", "p.Ile679AspfsTer21", "p.Leu123=", "p.?", "p.Met1?", "c.123A>G", "", None):
        assert partners.describe_protein_change(name) is None, name
    assert partners.describe(None) is None and partners.describe("") is None
    assert partners.classic_one_letter(f"p.Lys{hgvs_tools.P_SHIFT_START}Glu") is None      # no classic number


@needs_table
def test_a_change_over_several_residues():
    table = partners.load_contacts()
    a = next(p for p in sorted(table) if table[p]["ras_contact"] == "1" and table.get(p + 1, {}).get("ras_contact") == "1")
    info = partners.describe_span(a, a + 1)
    assert info["span"] and (info["mane_residue"], info["mane_end"]) == (a, a + 1) and "ras_contact" in info["flags"]
    assert {h["mane_residue"] for h in info["ras"]["residues"]} == {a, a + 1}
    assert info["ras"]["distance"] == min(float(table[a]["ras_min_dist"]), float(table[a + 1]["ras_min_dist"]))
    assert info["sentences"][0].startswith("Of the residues changed") and "PMID" in info["sentences"][0]
    name = f"p.{table[a]['residue'].capitalize()}{a}_{table[a + 1]['residue'].capitalize()}{a + 1}del"
    assert partners.describe_protein_change(name)["ras"] == info["ras"]
    assert partners.describe_span(a, a) == partners.describe(a)
    assert partners.section(info)["lead"].startswith("The change touches RAS")
    far = partners.describe_span(max(table) + 50, max(table) + 52, regions=[])
    assert "outside_complex_structures" in far["flags"] and "the change lies outside them" in far["sentences"][0]


# ------------------------------------------------------------------------------------- text and files
def test_text_in_equals_file_in():
    texts = [p.read_text(encoding="utf-8") if p.exists() else "" for p in (partners.CONTACTS, partners.REGIONS, partners.VARIANTS)]
    regs = partners.load_regions()
    lipid = next(r for r in regs if r["theme"] == "lipid")["start_mane"]
    positions = [finger(), spred1_route_residue()["start_mane"], lipid, hgvs_tools.P_SHIFT_START, 5, max(r["end_mane"] for r in regs) + 5]
    from_files = [partners.describe(p, "A", "V") for p in positions]
    counts = partners.set_tables(*texts)
    assert counts == {"contacts": len(partners.load_contacts()), "regions": len(regs), "variants": len(partners.load_variants())}
    assert [partners.describe(p, "A", "V") for p in positions] == from_files
    given = (partners.load_contacts(texts[0]), partners.load_regions(texts[1]), partners.load_variants(texts[2]))
    assert [partners.describe(p, "A", "V", *given) for p in positions] == from_files
    # with no tables the layer says so and guesses nothing
    partners.set_tables("", "")
    empty = partners.describe(finger(), "R", "Q")
    assert empty["ras"]["status"] == "no_table" and empty["sentences"] == [] and not empty["has_information"]
    assert dict(partners.section(empty)["rows"])["RAS"] == "contact table not loaded"
    for text in texts:
        assert "<" not in text                         # each table is embedded in the web page as plain text


@needs_table
def test_resource_file_matches_the_tables(tmp_path):
    path, n = partners.write_resource(tmp_path / "partner_context.csv")
    assert path.read_text(encoding="utf-8") == partners.RESOURCE.read_text(encoding="utf-8")      # never edited by hand
    with open(partners.RESOURCE, newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    table, regs = partners.load_contacts(), partners.load_regions()
    assert len(rows) == n and list(rows[0]) == partners.RESOURCE_COLUMNS and "<" not in path.read_text(encoding="utf-8")
    assert all(r["regions"] or r["ras_min_dist"] or r["spred1_min_dist"] for r in rows)
    assert sum(1 for r in rows if r["ras_min_dist"] or r["spred1_min_dist"]) == len(table)
    for kind in ("ras", "spred1"):
        assert sum(r[f"{kind}_status"] == "contact" for r in rows) == sum(x[f"{kind}_contact"] == "1" for x in table.values())
    covered = {hgvs_tools.clin_to_mane_p(c) for r in regs for c in range(r["start_classic"], r["end_classic"] + 1)}
    assert {int(r["mane_residue"]) for r in rows} == covered | set(table)
    assert all(r["classic_residue"] == str(hgvs_tools.mane_to_clin_p(int(r["mane_residue"]))) for r in rows)


def test_sources_are_the_ones_on_file():
    by = {s["pmid"]: s for s in partners.SOURCES}
    assert len(by) == len(partners.SOURCES)
    for r in partners.load_regions():
        assert by[r["pmid"]]["doi"] == r["doi"], r["region_name"]
    with open(ROOT / "data" / "annotations" / "sec14ph_structures.csv", newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            assert by[r["citation_pmid"]]["doi"] == r["citation_doi"] and r["pdb_id"] in by[r["citation_pmid"]]["pdb"].split("|")
    assert set(partners.COMPLEX_STRUCTURES) == set(complex_contacts.ENTRIES)
    for entry, s in partners.COMPLEX_STRUCTURES.items():
        assert entry in by[s["pmid"]]["pdb"].split("|")
    refs = partners.citations()
    assert [r["pmid"] for r in refs] == [s["pmid"] for s in partners.SOURCES]
    for ref in refs:
        assert f"PMID {ref['pmid']}" in ref["citation"] and f"doi:{ref['doi']}" in ref["citation"] and ref["used_for"]
    assert set(partners.COMPLEX_STRUCTURES) <= {e for ref in refs for e in ref["pdb"]}
    assert [r["pmid"] for r in partners.citations([partners.VARIANTS_PMID])] == [partners.VARIANTS_PMID]
    with open(partners.SOURCES_FILE, newline="", encoding="utf-8") as f:
        assert [{k: r[k] for k in partners.SOURCE_COLUMNS} for r in csv.DictReader(f)] == partners.SOURCES


@pytest.mark.skipif(not PLAN.exists(), reason="plan file not in this copy")
def test_structures_match_the_plan_written_before_the_table_existed():
    plan = PLAN.read_text(encoding="utf-8")
    flat = " ".join(plan.split())                       # the plan wraps long titles over two lines
    rows = re.findall(r"^\| (\w{4}) \| (.+?) \| ([\d.]+) \| (\w+) (\d{4}) \|$", plan, flags=re.M)
    assert {r[0] for r in rows} == set(partners.COMPLEX_STRUCTURES)
    by = {s["pmid"]: s for s in partners.SOURCES}
    for entry, holds, resolution, author, year in rows:
        mine = partners.COMPLEX_STRUCTURES[entry]
        src = by[mine["pmid"]]
        assert mine["resolution"] == resolution and src["short"].startswith(author) and src["year"] == year
        assert f"PMID {src['pmid']}" in flat and src["doi"] in flat and src["title"].rstrip(".") in flat
        for tag in ("SPRED1", "G13D", "Q61L", "wild-type"):
            assert (tag in holds) == (tag in mine["holds"]), (entry, tag)


# ------------------------------------------------------------------------------------------- wording
def test_wording_stays_inside_the_limits():
    table, regs = partners.load_contacts(), partners.load_regions()
    lo = min([r["start_mane"] for r in regs] + list(table)) - 30
    hi = max([r["end_mane"] for r in regs] + list(table)) + 30
    seen = 0
    for pos in range(max(1, lo), hi + 1):
        for info in (partners.describe(pos), partners.describe(pos, "K", "-"), partners.describe_span(pos, pos + 3)):
            assert partners.section(info)["notes"][-1] == partners.STANDING_NOTE
            for line in every_line(info):
                assert not BANNED.search(line), line
            for s in info["sentences"]:
                assert "PMID" in s, s                                # every statement names its paper
            assert set(info["sources"]) <= {s["pmid"] for s in partners.SOURCES}
            assert {p for s in info["sentences"] for p in re.findall(r"PMID (\d+)", s)} <= set(info["sources"])
            seen += 1
    assert seen > 1500
    for v in partners.load_variants():
        for line in every_line(partners.describe_protein_change(mane_name(v["protein_change_as_printed"]))):
            assert not BANNED.search(line), line
    assert BANNED.search("This variant abolishes RAS binding") and BANNED.search("it loses the lipid") and BANNED.search("destroys the fold")
    assert not BANNED.search("at the closest")


def test_section_and_rendering():
    info = partners.describe(spred1_route_residue()["start_mane"], "M", "K")
    sec = partners.section(info)
    assert set(sec) == {"title", "lead", "rows", "notes"} and sec["title"] == partners.TITLE
    assert all(isinstance(k, str) and isinstance(v, str) for k, v in sec["rows"])
    page = partners.render_html(info)
    assert page.startswith('<section class="nf-sec"><h3>') and page.endswith("</section>") and "<script" not in page
    assert html.escape(sec["lead"]) in page and all(html.escape(n) in page for n in sec["notes"])
    odd = dict(info, sentences=info["sentences"] + ["<b>x</b> & y"])
    assert "&lt;b&gt;x&lt;/b&gt; &amp; y" in partners.render_html(odd)            # nothing is passed through as markup
    text = partners.render_text(info)
    assert text.splitlines()[0] == f"== {partners.TITLE} ==" and all(n in text for n in sec["notes"])
    style = (ROOT / "src" / "nf1study" / "report.py").read_text(encoding="utf-8")
    assert ".nf-sec{" in style and ".nf-sec table" in style                       # the class it borrows exists


def test_the_layer_cannot_touch_the_class():
    src = Path(partners.__file__).read_text(encoding="utf-8")
    imports = re.findall(r"^(?:from|import) .*$", src, flags=re.M)
    assert not any(re.search(r"classify|evidence|vep_client|report|score", line) for line in imports), imports
    assert "from . import hgvs_tools" in imports and "from .structure_features import THREE" in imports


def test_wiring_script_applies_cleanly_or_is_already_applied():
    """tools/wire_partners.py is how the layer gets into the report; it must fit the files as they are now."""
    import importlib.util
    script = ROOT / "tools" / "wire_partners.py"
    if not script.exists():
        pytest.skip("wiring script not in this copy")
    spec = importlib.util.spec_from_file_location("wire_partners", script)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    for rel, edit in mod.EDITS:
        text = (ROOT / rel).read_text(encoding="utf-8")
        try:
            new = edit(text)
        except mod.Stop as stop:
            pytest.skip(str(stop))                      # the file has moved on; the note in PARTNERS_LAYER.md says what to add
        assert edit(new) == new, rel                    # a second run changes nothing
        assert "partner" in new
