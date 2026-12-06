import gzip
import json

import pytest
import utils as ut

SAMPLE = {"abc": {"product": "thing", "db_xrefs": ["a", "b"]}, "def": {"product": "other"}}


@pytest.mark.parametrize("name", ["db.json", "db.json.gz", "db.pkl", "db.pickle"])
def test_pangenome_roundtrip(tmp_path, name):
    path = tmp_path / name
    ut.dump_pangenome(SAMPLE, path)
    assert ut.load_pangenome(path) == SAMPLE


def test_json_gz_is_actually_gzipped(tmp_path):
    path = tmp_path / "db.json.gz"
    ut.dump_pangenome(SAMPLE, path)
    with gzip.open(path, "rt") as fh:
        assert json.load(fh) == SAMPLE


def test_dump_json_is_compact_by_default(tmp_path):
    path = tmp_path / "x.json"
    ut.dump_json({"a": 1, "b": [1, 2]}, path)
    assert path.read_text() == '{"a":1,"b":[1,2]}'


def test_dump_json_indent(tmp_path):
    path = tmp_path / "x.json"
    ut.dump_json({"a": 1}, path, indent=2)
    assert "\n" in path.read_text()
    assert ut.load_json(path) == {"a": 1}


def test_dump_pickle_is_atomic_and_leaves_no_tmp(tmp_path):
    path = tmp_path / "x.pkl"
    ut.dump_pickle({"old": 1}, path)
    ut.dump_pickle({"new": 2}, path)
    assert ut.load_pickle(path) == {"new": 2}
    assert not (tmp_path / "x.pkl.tmp").exists()


def test_format_detection(tmp_path):
    assert ut._format(tmp_path / "a.json") == (".json",)
    assert ut._format(tmp_path / "a.json.gz") == (".json", ".gz")
    assert ut._format(tmp_path / "a.b.pkl") == (".pkl",)


@pytest.mark.parametrize("name", ["db.txt", "db.gz", "db"])
def test_unsupported_format_raises(tmp_path, name):
    with pytest.raises(KeyError):
        ut.dump_pangenome(SAMPLE, tmp_path / name)
