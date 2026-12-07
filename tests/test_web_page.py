"""The no-install web page, opened in a real browser.

Stored Ensembl answers stand in for the internet, and a local copy of the Python engine stands in for
the public CDN, so the check is repeatable. It is skipped where no browser, no local engine or no
stored answers are available (for example on a machine that only runs the pipeline).

To run it:  npm install pyodide   in any folder, then point NF1_PYODIDE_DIR at node_modules/pyodide.
"""
import json
import os
import subprocess
import sys
from pathlib import Path
from urllib.parse import unquote, urlparse

import pytest

ROOT = Path(__file__).resolve().parents[1]
PAGE = ROOT / "web" / "NF1 variant tool.html"
ENGINE = Path(os.environ.get("NF1_PYODIDE_DIR", ROOT.parent / "webtest" / "node_modules" / "pyodide"))
CACHE = ROOT / "data" / "cache" / "vep"
CHROME = os.environ.get("NF1_CHROME", "/usr/bin/google-chrome")
TYPES = {".mjs": "text/javascript", ".js": "text/javascript", ".wasm": "application/wasm",
         ".json": "application/json", ".zip": "application/zip"}
MISMATCH = ("Unable to parse HGVS notation 'ENST00000356175:c.4538C>T':  : Reference allele extracted from "
            "ENST00000356175:31261734-31261734 (G) does not match reference allele given by HGVS notation "
            "ENST00000356175:c.4538C>T (C)")
CORS = {"Access-Control-Allow-Origin": "*"}
# the stored answers are filed under the classic name; this is the same variant under its other name
SAME_VARIANT = {"ENST00000358273:c.5488C>T": "ENST00000356175:c.5425C>T"}


def test_page_is_built_from_the_current_code():
    r = subprocess.run([sys.executable, str(ROOT / "tools" / "build_web.py"), "--check"], capture_output=True, text=True)
    assert r.returncode == 0, r.stdout + r.stderr


@pytest.fixture(scope="module")
def page():
    api = pytest.importorskip("playwright.sync_api")
    if not (ENGINE / "pyodide.mjs").exists() or not Path(CHROME).exists() or not CACHE.exists():
        pytest.skip("needs a browser, a local copy of the Python engine and the stored answers")
    from nf1study import vep_client
    asked = []

    def engine(route):
        f = ENGINE / route.request.url.rsplit("/", 1)[1]
        if f.exists():
            route.fulfill(status=200, body=f.read_bytes(), headers=dict(CORS, **{"Content-Type": TYPES.get(f.suffix, "application/octet-stream")}))
        else:
            route.fulfill(status=404, headers=CORS)

    def lookup(route):
        name = unquote(urlparse(route.request.url).path.rsplit("/", 1)[1])
        asked.append(name)
        f = vep_client._cache_file(CACHE, SAME_VARIANT.get(name, name))
        if f.exists():
            route.fulfill(status=200, content_type="application/json", body="[" + f.read_text() + "]", headers=CORS)
        else:
            err = MISMATCH if name == "ENST00000356175:c.4538C>T" else f"Unable to parse HGVS notation '{name}'"
            route.fulfill(status=400, content_type="application/json", body=json.dumps({"error": err}), headers=CORS)

    with api.sync_playwright() as p:
        browser = p.chromium.launch(executable_path=CHROME, args=["--no-sandbox"])
        pg = browser.new_page()
        errors = []
        pg.on("pageerror", lambda e: errors.append(str(e)))
        pg.route("https://cdn.jsdelivr.net/**", engine)
        pg.route("https://rest.ensembl.org/**", lookup)
        pg.goto(PAGE.as_uri())
        pg.wait_for_function("document.getElementById('go').disabled === false", timeout=180000)
        pg.asked, pg.errors = asked, errors
        yield pg
        browser.close()


def ask(pg, text, numbering="clinical"):
    pg.check(f"input[name=numbering][value={numbering}]")
    pg.fill("#variant", text)
    pg.click("#go")
    pg.wait_for_function("document.getElementById('go').disabled === false && "
                         "!document.getElementById('status').textContent.startsWith('Looking')", timeout=60000)
    return pg.inner_text("#result"), pg.inner_text("#status")


def test_engine_loads_without_errors(page):
    assert page.inner_text("#status").startswith("Ready")
    assert page.errors == []


def test_known_variant_gives_the_same_report_as_the_pipeline(page):
    from nf1study import report, structure_features, vep_client
    text, status = ask(page, "c.5425C>T")
    assert status == "Done."
    assert "Damaging missense outside the GAP domain" in text
    assert "c.5425C>T p.Arg1809Cys" in text and "c.5488C>T p.Arg1830Cys" in text
    assert "PM1 (strong, pathogenic)" in text          # p.Arg1809: one of the NF1 panel's PM1 residues (v0.3)
    # the page must show exactly what the pipeline code produces from the same stored answer
    rec = json.loads(vep_client._cache_file(CACHE, "ENST00000356175:c.5425C>T").read_text())
    rd = {"typed": "c.5425C>T", "repairs": []}
    native = report.render_html(report.build_report(vep_client.flatten(rec), rd, structure_features.load_table(),
                                                    looked_up_as="ENST00000356175:c.5425C>T"))
    same = page.evaluate("(h) => { const d = document.createElement('div'); d.innerHTML = h; "
                         "return d.innerHTML === document.getElementById('result').innerHTML; }", native)
    assert same


def test_splicing_variant_with_a_missense_name(page):
    text, _ = ask(page, "c.1466A>G")
    assert "Splicing change predicted" in text and "p.Tyr489Cys" in text


def test_a_slip_in_the_name_is_repaired_and_reported(page):
    text, status = ask(page, "5425C>T")
    assert status == "Done." and "added the missing 'c.'" in text


def test_name_that_does_not_fit_the_gene_gets_a_suggestion(page):
    text, status = ask(page, "c.4538C>T")
    assert status.startswith("No report")
    assert "The gene has G at this position" in text
    assert "c.4537C>T p.Arg1513Ter" in text and "position moved by -1" in text


def test_the_other_numbering(page):
    text, _ = ask(page, "c.5488C>T", numbering="mane")
    assert "c.5425C>T p.Arg1809Cys" in text
    assert "ENST00000358273:c.5488C>T" in page.asked


def test_names_the_page_cannot_use(page):
    text, status = ask(page, "p.Arg1809Cys")
    assert status.startswith("No report") and "Please give the DNA name" in text
    text, _ = ask(page, "whole gene deletion")
    assert "Whole-gene deletion" in text and "PVS1" in text


def test_example_buttons_work(page):
    page.click("#chips button >> nth=1")
    page.wait_for_function("document.getElementById('status').textContent === 'Done.'", timeout=60000)
    assert "Truncating" in page.inner_text("#result")
    assert page.errors == []
