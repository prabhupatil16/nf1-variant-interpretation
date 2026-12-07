"""The bridge between the no-install web page and the Python rules.

The page runs these same modules in the browser (Python compiled to WebAssembly). JavaScript only
fetches answers from the Ensembl service; reading the name, the rules, the evidence codes and the
report text all happen here, in the code that the test suite checks.

The exchange is a loop. The page calls run(text, results). If lookups are still missing, the answer
names them; the page fetches them and calls run again with everything it has so far.
"""
import html
import json

from . import partners, report, rna_flag, structure_features

_TABLE = None


class _Need(Exception):
    pass


def set_structure_table(csv_text):
    global _TABLE
    _TABLE = structure_features.load_table(csv_text)
    return len(_TABLE)


def set_pangolin_table(csv_text):
    return rna_flag.set_table(csv_text)


def set_partner_tables(contacts_csv, regions_csv, variants_csv=""):
    return sum(partners.set_tables(contacts_csv, regions_csv, variants_csv).values())


def run(text, results_json="{}", numbering="clinical"):
    """results_json: {lookup name: {"record": {...}} or {"error": "..."}}.

    Returns JSON: {"need": [lookup names]} or {"html": "...", "count": number of reports}.
    """
    results = json.loads(results_json or "{}")

    def fetch(names):
        missing = [n for n in names if n not in results]
        if missing:
            raise _Need(missing)
        return {n: (results[n]["record"] if "record" in results[n] else {"error": results[n].get("error", "")})
                for n in names}

    try:
        items = report.report_for_text(text, None, _TABLE, numbering=numbering, fetch=fetch)
    except _Need as need:
        return json.dumps({"need": need.args[0]})
    parts = [report.render_html(rep) if rep else f'<p class="nf-msg">{html.escape(msg)}</p>' for rep, msg in items]
    return json.dumps({"html": "\n".join(parts), "count": sum(1 for rep, _ in items if rep)})
