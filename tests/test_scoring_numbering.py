"""A name written in the longer-transcript numbering must be looked up on that transcript."""
from nf1study import hgvs_tools, vep_client


def test_prefixed_name_goes_to_its_own_transcript():
    rd = hgvs_tools.read_variant_name("NM_001042492.3:c.5609G>A")
    assert rd["numbering"] == "mane"
    assert vep_client.lookup_name(rd["notations"][0], rd["numbering"]) == "ENST00000358273:c.5609G>A"
    rd = hgvs_tools.read_variant_name("c.5546G>A")
    assert vep_client.lookup_name(rd["notations"][0], rd["numbering"]) == "ENST00000356175:c.5546G>A"


def test_scorer_uses_the_reader_numbering():
    """The scorer hands the reader's numbering to the resolver, and the resolver looks the name up on that transcript."""
    import inspect
    from nf1study import resolve, score_variants
    src = inspect.getsource(score_variants.main)
    assert "resolve.resolve(n, numbering, fetch" in src and "CLIN_TX}:{n}" not in src
    asked = []

    def fetch(names):
        asked.extend(names)
        return {n: {"error": "stop here"} for n in names}

    resolve.resolve("c.5609G>A", "mane", fetch)
    resolve.resolve("c.5546G>A", "clinical", fetch)
    assert asked == ["ENST00000358273:c.5609G>A", "ENST00000356175:c.5546G>A"]


def test_scorer_never_reads_another_gene_as_nf1():
    import inspect
    from nf1study import score_variants
    assert '(r.get("gene") or "NF1").strip().upper() != "NF1"' in inspect.getsource(score_variants.main)
