import manage_pkls
import pytest
import utils as ut
from conftest import read_pickle, write_pickle


@pytest.fixture
def sample_pickles(tmp_path):
    data = {
        "s1": {"features": [{"type": "cds", "locus": "s1_1"}], "sequences": []},
        "s2": {"features": [{"type": "cds", "locus": "s2_1"}], "sequences": []},
        "s3": {"features": [], "sequences": []},
    }
    paths = [write_pickle(tmp_path / f"{sid}.cds-only.pkl", d) for sid, d in data.items()]
    return data, paths


def test_batch_maps_sample_ids_to_data_in_order(sample_pickles):
    data, paths = sample_pickles
    batch = manage_pkls.batch_pickles(["s1", "s2", "s3"], paths)
    assert batch == data
    assert list(batch) == ["s1", "s2", "s3"]


def test_batch_uses_given_ids_not_file_names(sample_pickles):
    data, paths = sample_pickles
    batch = manage_pkls.batch_pickles(["x", "y", "z"], paths)
    assert batch["x"] == data["s1"]


def test_batch_length_mismatch_raises(sample_pickles):
    _, paths = sample_pickles
    with pytest.raises(ValueError, match="Mismatch"):
        manage_pkls.batch_pickles(["s1", "s2"], paths)


def test_unbatch_writes_one_file_per_sample(tmp_path, sample_pickles):
    data, _ = sample_pickles
    out_dir = tmp_path / "nested" / "out"
    written = manage_pkls.unbatch_pickles(data, out_dir, ".cds.pkl")

    assert set(written) == set(data)
    for sid, path in written.items():
        assert path == out_dir / f"{sid}.cds.pkl"
        assert read_pickle(path) == data[sid]


def test_batch_unbatch_roundtrip(tmp_path, sample_pickles):
    data, paths = sample_pickles
    batch_path = tmp_path / "batch.pkl"
    ut.dump_pickle(manage_pkls.batch_pickles(list(data), paths), batch_path)

    written = manage_pkls.unbatch_pickles(ut.load_pickle(batch_path), tmp_path / "un", ".pkl")
    assert {sid: read_pickle(p) for sid, p in written.items()} == data


def test_write_manifest(tmp_path):
    manifest = tmp_path / "manifest.tsv"
    manage_pkls.write_manifest({"s1": tmp_path / "s1.pkl", "s2": tmp_path / "s2.pkl"}, manifest)
    lines = manifest.read_text().splitlines()
    assert lines[0] == "sample_id\tpath"
    assert lines[1:] == [f"s1\t{tmp_path / 's1.pkl'}", f"s2\t{tmp_path / 's2.pkl'}"]
