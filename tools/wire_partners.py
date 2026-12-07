"""Wires the partners and lipid-module layer (src/nf1study/partners.py) into the report and the web page.

    python tools/wire_partners.py --check     says what would change, changes nothing
    python tools/wire_partners.py             makes the four edits, then run: python tools/build_web.py

Written as a script so the steps are exact and repeatable; each edit is anchored on one line that must
occur exactly once, and a file that already has the edit is left alone. Proved on a copy of the project
on 2026-12-06 (reports, the built page, and the page opened in a browser). It edits:

  src/nf1study/report.py    one import, one block after the "Protein check" section, one key in "data"
  src/nf1study/webapi.py    one import, one function set_partner_tables(...)
  tools/build_web.py        "partners" in MODULES, three tables added to the page
  web/template.html         three plain-text blocks, one line that hands them to Python

The layer is descriptive. It adds a section; it does not touch the class, the scores or the evidence codes.
"""
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


class Stop(Exception):
    pass


def once(text, old, new, where):
    if text.count(old) != 1:
        raise Stop(f"{where}: expected exactly one line '{old.strip()[:60]}', found {text.count(old)}. Nothing was changed.")
    return text.replace(old, new)


def report(s):
    if "partners.describe_protein_change" in s:
        return s
    s, n = re.subn(r"^(from \. import .*?)structure_features", r"\1partners, structure_features", s, count=1, flags=re.M)
    if n != 1:
        raise Stop("report.py: the line 'from . import ... structure_features ...' was not found. Nothing was changed.")
    s = once(s, '''    sections.append({"title": "Protein check", "lead": lead, "rows": rows, "notes": notes})
''', '''    sections.append({"title": "Protein check", "lead": lead, "rows": rows, "notes": notes})

    # ---- partners and lipid module (descriptive; never enters the class)
    partner_info = partners.describe_protein_change(flat.get("hgvs_p_mane"))
    if partner_info and partner_info["has_information"]:
        sections.append(partners.section(partner_info))
''', "report.py")
    return once(s, '"evidence": ev, "structure": structure},', '"evidence": ev, "structure": structure, "partners": partner_info},', "report.py")


def webapi(s):
    if "set_partner_tables" in s:
        return s
    s = once(s, "from . import report, structure_features", "from . import partners, report, structure_features", "webapi.py")
    return once(s, '''def run(text, results_json="{}", numbering="clinical"):''', '''def set_partner_tables(contacts_csv, regions_csv, variants_csv=""):
    return sum(partners.set_tables(contacts_csv, regions_csv, variants_csv).values())


def run(text, results_json="{}", numbering="clinical"):''', "webapi.py")


def build_web(s):
    if "{{CONTACTS_CSV}}" in s:
        return s
    s = once(s, '"structure_features",', '"structure_features", "partners",', "build_web.py")
    s = once(s, '''    assert "<" not in table
''', '''    assert "<" not in table
    extra = {"{{CONTACTS_CSV}}": ROOT / "src" / "nf1study" / "resources" / "complex_contacts.csv",
             "{{REGIONS_CSV}}": ROOT / "data" / "annotations" / "neurofibromin_regions.csv",
             "{{LIPID_VARIANTS_CSV}}": ROOT / "data" / "annotations" / "sec14ph_patient_variants.csv"}
    extra = {key: path.read_text(encoding="utf-8") for key, path in extra.items()}
    assert not any("<" in text for text in extra.values())
''', "build_web.py")
    return once(s, '''        "{{STRUCTURE_CSV}}": table,
''', '''        "{{STRUCTURE_CSV}}": table,
        **extra,
''', "build_web.py")


def template(s):
    if 'id="partner-contacts"' in s:
        return s
    s = once(s, '''<script type="text/plain" id="structure-table">{{STRUCTURE_CSV}}</script>''',
             '''<script type="text/plain" id="structure-table">{{STRUCTURE_CSV}}</script>
<script type="text/plain" id="partner-contacts">{{CONTACTS_CSV}}</script>
<script type="text/plain" id="partner-regions">{{REGIONS_CSV}}</script>
<script type="text/plain" id="partner-variants">{{LIPID_VARIANTS_CSV}}</script>''', "template.html")
    return once(s, '''      web.set_structure_table($("structure-table").textContent);''',
                '''      web.set_structure_table($("structure-table").textContent);
      web.set_partner_tables($("partner-contacts").textContent, $("partner-regions").textContent, $("partner-variants").textContent);''',
                "template.html")


EDITS = [("src/nf1study/report.py", report), ("src/nf1study/webapi.py", webapi),
         ("tools/build_web.py", build_web), ("web/template.html", template)]


def main(argv=None, root=ROOT):
    check = "--check" in (argv if argv is not None else sys.argv[1:])
    try:
        new = {}
        for rel, edit in EDITS:                       # work everything out first, so a stop leaves all four files as they were
            old = (Path(root) / rel).read_text(encoding="utf-8")
            new[rel] = (old, edit(old))
    except Stop as e:
        print("STOPPED:", e)
        return 1
    for rel, (old, text) in new.items():
        if old == text:
            print(f"{rel}: already wired")
        elif check:
            print(f"{rel}: would be edited")
        else:
            (Path(root) / rel).write_text(text, encoding="utf-8")
            print(f"{rel}: edited")
    return 0


if __name__ == "__main__":
    sys.exit(main())
