"""Valero 2011: the extraction must reproduce the totals the paper states."""
import collections

from nf1study import extract_valero, hgvs_tools


def test_totals_match_the_paper():
    rows = extract_valero.extract()
    by = collections.Counter(r["table"] for r in rows)
    # "identified in 93 patients"; Table 2 is headed "in 53 of 56 Unrelated NF1 Patients"
    assert by == {"Table 2": 53, "Supplementary table": 40} and len(rows) == 93
    assert [r["row_order"] for r in rows if r["table"] == "Table 2"] == list(range(1, 54))
    assert len({r["patient_id"] for r in rows}) == 93
    # every patient was studied at RNA level, so every row carries an RNA result
    assert all(r["rna_change_reported"].startswith("r.") for r in rows)
    assert all(r["type_reported"] for r in rows)
    # whole-gene deletions: six in Table 2 (lines 1 to 6) and four in the supplementary table
    assert sum(r["type_reported"] == "D" for r in rows) == 10


def test_rows_spot_checked_against_the_pdf_text():
    rows = {(r["table"], r["patient_id"]): r for r in extract_valero.extract()}
    r = rows[("Table 2", "NF323.3")]
    assert (r["dna_change"], r["rna_change_reported"], r["protein_change"]) == ("c.204+1G>A", "r.100_204del", "p.Val34_Met68del")
    r = rows[("Table 2", "NF304.3")]          # a name the PDF breaks across two lines
    assert r["dna_change"] == "c.1260+1604A>G" and r["rna_change_reported"] == "r.1260_1261ins1260+1605_1261-3109"
    r = rows[("Supplementary table", "NF283.3")]
    assert (r["dna_change"], r["rna_change_reported"], r["type_reported"]) == ("c.6801A>G", "r.6757_6858del", "SP")
    assert rows[("Table 2", "NF350.1")]["parse_flag"] == "no DNA name given in the paper"


def test_names_are_readable():
    status = collections.Counter(hgvs_tools.read_variant_name(r["dna_change"])["status"] for r in extract_valero.extract())
    # the unreadable one is an Alu insertion. Since tool version 0.2.1 the three exon-level changes written with
    # their breakpoints (c.61-5185_204+1599del, c.4773-43151_8315-5891del, c.6999+164_7126+180dup: the paper's
    # own types ED, MD and EDUP) are read as structural, like the exon deletions named in words.
    assert status == {"ok": 76, "structural": 16, "unreadable": 1}
