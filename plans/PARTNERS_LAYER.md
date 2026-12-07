# Partners and lipid module: a descriptive layer for the report

Written 2026-12-06 (overnight job). Code: `src/nf1study/partners.py`. Tests: `tests/test_partners.py` (20).
Scope as decided by the user: RAS, SPRED1 and the lipid layer. Dendritic spines are not in it.
Not yet wired into the report; the last section says how.

## What it says

For one amino-acid position (or an in-frame change over several), three kinds of line:

1. **RAS and SPRED1.** Whether the normal amino acid touches the partner (4.5 angstrom or less), is close
   (8 or less) or is not near, with the distance and the crystal structure it was measured in. Read from
   `resources/complex_contacts.csv`: 301 residues, MANE 1205 to 1549; 38 touch RAS, 20 touch SPRED1, none both.
2. **Lipid module and SPRED1 route.** Which mapped region the position lies in, with the role, evidence and
   paper exactly as `data/annotations/neurofibromin_regions.csv` gives them.
3. **A published laboratory result, only for the exact variant studied** (the ten Sec14-PH patient variants
   in `sec14ph_patient_variants.csv`, and the notes on single residues such as K1750 and M1215).

Every statement carries its structure or paper (a test checks each line for a PMID).

## What it must not say (enforced by tests over every residue)

- Never that the change alters binding, recruitment or stability. A contact or a region says where a change
  sits, not what it does. The words "abolish", "loses", "destroys" and "disrupt" cannot appear.
- Inside the lipid module it adds: not evidence that lipid binding is changed (purified patient variants
  kept their lipid, Welti 2011), and no source shows the module anchoring the protein to the membrane.
- Outside the crystallised fragment it says "no value", and that this is no evidence for or against a contact.
- A result published for one variant is never transferred to another change at the same residue.
- The whole-construct row (evidence level "indirect") is kept in the data but produces no line.
- It imports neither the classifier nor the evidence codes, so it cannot change a class (tested).

## Numbering

The contact table and the report are MANE; the region and variant files are classic. Conversion is by
`hgvs_tools` only. The 21 amino acids that only the longer protein has (MANE 1371 to 1391, computed, not
typed) get no distance and no region, and the line says why. A region file whose two numberings disagree
is refused on loading.

## Files made

| File | What |
|---|---|
| `src/nf1study/partners.py` | the module |
| `src/nf1study/resources/partner_context.csv` | 641 rows, MANE 1176 to 1837: 301 with a distance, 257 in the lipid module (22 at lid or lock landmarks), 168 in a SPRED1-binding region, 230 covered only by the indirect row. Made by `python -m nf1study.partners`, never by hand |
| `data/annotations/partner_sources.csv` | the seven full references |
| `tests/test_partners.py` | 20 tests |
| `tools/wire_partners.py` | the wiring, as a script |

API: `describe(mane_pos, ref, alt)`, `describe_span(start, end)`, `describe_protein_change("p.Arg1276Gln")`
(takes `hgvs_p_mane` as the lookup returns it; `None` for stops, frameshifts and unchanged protein),
`section(info)` (the `{"title","lead","rows","notes"}` shape that `report.render_html` already draws),
`render_html(info)`, `render_text(info)`, `citations(pmids=None)`, `set_tables(contacts, regions, variants)`
for the web page, `write_resource()`. `info["has_information"]` says whether the section is worth showing.

## How to wire it in

`python tools/wire_partners.py --check`, then without `--check`, then `python tools/build_web.py`.
It makes these edits (each anchored on a line that must occur once; a second run changes nothing):

- `report.py`: add `partners` to the `from . import` line. After the "Protein check" section is appended:
  ```python
  partner_info = partners.describe_protein_change(flat.get("hgvs_p_mane"))
  if partner_info and partner_info["has_information"]:
      sections.append(partners.section(partner_info))
  ```
  and add `"partners": partner_info` to the report's `"data"`.
- `webapi.py`: `set_partner_tables(contacts_csv, regions_csv, variants_csv="")` calling `partners.set_tables`.
- `tools/build_web.py`: `"partners"` in `MODULES`; three more fills (`{{CONTACTS_CSV}}`, `{{REGIONS_CSV}}`,
  `{{LIPID_VARIANTS_CSV}}`).
- `web/template.html`: three `<script type="text/plain">` blocks and one call to `web.set_partner_tables(...)`.

Proved on two copies of the project, not on the project itself: reports for c.3827G>A, c.4267A>G,
c.4538_4540del and c.5425C>T gain the section; class and evidence points are identical with and without
it; the page builds (270 KB) and passes the browser tests, including "the page shows exactly what the
pipeline produces".

Still to decide when wiring: where the full references are printed. Each line carries a short citation;
`partners.citations(info["sources"])` gives the full ones. The user asked that the original structures be
cited wherever they are used, so the page's "About" block and the README should list `partners.citations()`.
One title contains the word "Disruption", so do not run the banned-word check over the reference list.

## Not computed

- Residues lining the lipid cage. They need 2E2X (and 3PG7) from the Protein Data Bank, one run on the Mac
  (plan in REPORT_REGIONS.md). Until then the layer says "lies in the Sec14-like domain", nothing finer.
- No model of the changed protein and no stability score.
- Contacts exist only for the GAP-related domain, and with a GTP analogue rather than the transition state.
- The pre-specified RAS and SPRED1 contact tests (REPORT_COMPLEX_CONTACTS.md) are a separate job.

## Sources

According to PubMed (records retrieved 2026-12-06; author lists, titles and pages as PubMed gives them):

- Rabara et al. 2019, structures 6OB2 and 6OB3. PMID 31611389. [doi:10.1073/pnas.1908353116](https://doi.org/10.1073/pnas.1908353116)
- Yan et al. 2020, structures 6V65 and 6V6F. PMID 32697994. [doi:10.1016/j.celrep.2020.107909](https://doi.org/10.1016/j.celrep.2020.107909)
- D'Angelo et al. 2006, structure 2D4Q. PMID 16397625. [doi:10.1038/sj.embor.7400602](https://doi.org/10.1038/sj.embor.7400602)
- Welti et al. 2007, structure 2E2X. PMID 17187824. [doi:10.1016/j.jmb.2006.11.055](https://doi.org/10.1016/j.jmb.2006.11.055)
- Welti et al. 2011, structures 3P7Z, 3PEG, 3PG7. PMID 21089070. [doi:10.1002/humu.21405](https://doi.org/10.1002/humu.21405)
- Stowe et al. 2012. PMID 22751498. [doi:10.1101/gad.190876.112](https://doi.org/10.1101/gad.190876.112)
- Dunzendorfer-Matt et al. 2016. PMID 27313208. [doi:10.1073/pnas.1607298113](https://doi.org/10.1073/pnas.1607298113)

Which structure belongs to which paper comes from REPORT_COMPLEX_CONTACTS.md and
`data/annotations/sec14ph_structures.csv`; the tests compare every PMID and DOI with those files.
