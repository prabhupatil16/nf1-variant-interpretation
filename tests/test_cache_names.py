"""Stored answers are filed under the variant name. A very long name must not stop a run."""
from nf1study import vep_client

LONG = "ENST00000356175:c.6999+1163_6999+1164ins" + "TTCATAGAGAATAGAG" * 30      # 480 letters inserted


def test_long_name_is_shortened_and_stays_unique(tmp_path):
    a = vep_client._cache_file(tmp_path, LONG)
    b = vep_client._cache_file(tmp_path, LONG + "A")
    assert len(a.name) < 255 and a.name != b.name
    a.write_text("{}")                      # the file system accepts it
    assert a.exists()


def test_ordinary_names_are_unchanged():
    assert vep_client._cache_file("x", "ENST00000356175:c.5425C>T").name == "ENST00000356175_c.5425CgtT.json"
    assert vep_client._cache_file("x", "ENST00000356175:c.2970_2972del").name == "ENST00000356175_c.2970_2972del.json"


def test_offline_run_reports_long_name_as_pending(tmp_path):
    out = vep_client.fetch([LONG], tmp_path, offline=True)
    assert "not looked up" in out[LONG]["error"]
