"""Builds the no-install web page: one HTML file that carries the Python rules and the structure table.

    python tools/build_web.py            writes  web/NF1 variant tool.html
    python tools/build_web.py --check    exits 1 if the page on disk is older than the code

The page runs the very same modules the test suite checks, so the page and the pipeline cannot drift
apart. The Python engine (Pyodide) is loaded from a public CDN when the page opens.
"""
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from nf1study import __version__, report  # noqa: E402

PYODIDE_VERSION = "314.0.8"
MODULES = ["__init__", "classify", "evidence", "exon_boundaries", "hgvs_tools", "resolve", "structure_features", "partners",
           "rna_flag", "vep_client", "report", "webapi"]
OUT = ROOT / "web" / "NF1 variant tool.html"


def citations_html():
    """The structures and papers the report rests on, as list items. Read from the two source tables."""
    import csv
    import html
    from nf1study import partners
    with open(ROOT / "data" / "annotations" / "structure_sources.csv", newline="", encoding="utf-8") as f:
        first = list(csv.DictReader(f))
    items = []
    for r in first:
        text = f"{r['authors']}. {r['title']} {r['journal']}. {r['year']};{r['volume']}:{r['pages']}. PMID {r['pmid']}. doi:{r['doi']}."
        items.append((text, r["pdb"].replace("|", ", "), r["used_for"]))
    for c in partners.citations():
        items.append((c["citation"], ", ".join(c["pdb"]), c["used_for"]))
    out = []
    for text, pdb, used in items:
        tail = f" Used for: {used}" + (f" (PDB {pdb})" if pdb else "") + "."
        out.append(f"<li>{html.escape(text)}{html.escape(tail)}</li>")
    return "\n      ".join(out)


def build():
    page = (ROOT / "web" / "template.html").read_text()
    sources = {f"nf1study/{m}.py": (ROOT / "src" / "nf1study" / f"{m}.py").read_text() for m in MODULES}
    table = (ROOT / "src" / "nf1study" / "resources" / "7PGR_residue_features.csv").read_text()
    assert "<" not in table
    extra = {"{{CONTACTS_CSV}}": ROOT / "src" / "nf1study" / "resources" / "complex_contacts.csv",
             "{{REGIONS_CSV}}": ROOT / "data" / "annotations" / "neurofibromin_regions.csv",
             "{{LIPID_VARIANTS_CSV}}": ROOT / "data" / "annotations" / "sec14ph_patient_variants.csv",
             "{{PANGOLIN_CSV}}": ROOT / "src" / "nf1study" / "resources" / "pangolin_exon_edge.csv"}
    extra = {key: path.read_text(encoding="utf-8") for key, path in extra.items()}
    assert not any("<" in text for text in extra.values())
    fills = {
        "{{CITATIONS_HTML}}": citations_html(),
        "{{STYLE}}": report.STYLE.strip(),
        "{{VERSION}}": __version__,
        "{{PYODIDE_VERSION}}": PYODIDE_VERSION,
        "{{PY_SOURCES_JSON}}": json.dumps(sources).replace("</", "<\\/").replace("<!--", "\\u003c!--"),
        "{{STRUCTURE_CSV}}": table,
        **extra,
    }
    for key, value in fills.items():
        assert page.count(key) == 1, key
        page = page.replace(key, value)
    return page


if __name__ == "__main__":
    page = build()
    if "--check" in sys.argv:
        ok = OUT.exists() and OUT.read_text() == page
        print("web page is up to date" if ok else "web page is OUT OF DATE: run python tools/build_web.py")
        sys.exit(0 if ok else 1)
    OUT.write_text(page)
    print(f"wrote {OUT} ({len(page) // 1024} KB)")
