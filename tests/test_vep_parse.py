"""Checks the parser logic on a record shaped like the Ensembl answer.

The real proof that the parser reads the live service correctly is the regression check at the
start of score_variants.py: 22 live lookups must equal the values stored on 2026-12-05.
"""
from nf1study import classify, vep_client

RECORD = {
    "input": "ENST00000356175:c.528T>A", "seq_region_name": "17", "start": 31169939, "end": 31169939,
    "allele_string": "T/A",
    "transcript_consequences": [
        {"transcript_id": "ENST00000356175", "consequence_terms": ["missense_variant"],
         "hgvsc": "ENST00000356175.8:c.528T>A", "hgvsp": "ENSP00000348498.3:p.Asp176Glu",
         "alphamissense": {"am_pathogenicity": 0.9435, "am_class": "likely_pathogenic"},
         "spliceai": {"DS_AG": 0.01, "DS_AL": 0, "DS_DG": 0, "DS_DL": 0, "DP_AG": -48, "DP_AL": 16, "DP_DG": -22, "DP_DL": -48},
         "domains": [{"db": "PANTHER", "name": "PTHR10194"}]},
        {"transcript_id": "ENST00000358273", "consequence_terms": ["missense_variant"],
         "hgvsc": "ENST00000358273.9:c.528T>A", "hgvsp": "ENSP00000351015.4:p.Asp176Glu"},
    ],
    "colocated_variants": [
        {"id": "rs112306990", "clin_sig": ["benign", "likely_benign"],
         "frequencies": {"A": {"gnomade": 0.004159, "gnomadg": 0.003749}}},
        {"id": "COSV62191719"},
    ],
}


def test_flatten_and_classify():
    flat = vep_client.flatten(RECORD)
    assert flat["hgvs_p_clin"] == "p.Asp176Glu" and flat["start"] == 31169939
    assert flat["am_score"] == 0.9435 and flat["gnomad_exome_af"] == 0.004159
    assert flat["in_rasgap_domain"] == 0
    out = classify.classify(flat)
    assert out["class_tools_only"] == "MISSENSE_DAMAGING_NONGRD"
    assert out["class_final"] == "BENIGN_BY_FREQUENCY"
    assert "tool_called_damaging_but_too_common" in out["flags"]
