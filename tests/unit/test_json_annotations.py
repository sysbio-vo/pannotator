"""parse_annotation_json.py and merge_bulk_json_annotations.py"""

import merge_bulk_json_annotations as merge_bulk
import parse_annotation_json as parse_json
import pytest
from conftest import PROT_A, PROT_B, make_annotation, md5, write_json


def test_extract_protein_annotations_keys_by_hexdigest():
    a = make_annotation(PROT_A, "l1")
    b = make_annotation(PROT_B, "l2")
    result = parse_json.extract_protein_annotations({"features": [a, b]})
    assert result == {md5(PROT_A): a, md5(PROT_B): b}


def test_extract_protein_annotations_identical_proteins_collapse():
    a1 = make_annotation(PROT_A, "l1")
    a2 = make_annotation(PROT_A, "l2")
    result = parse_json.extract_protein_annotations({"features": [a1, a2]})
    assert list(result) == [md5(PROT_A)]
    assert result[md5(PROT_A)]["locus"] == "l2"  # last one wins


def test_extract_protein_annotations_requires_features_key():
    with pytest.raises(AssertionError):
        parse_json.extract_protein_annotations({"sequences": []})


def test_merge_jsons_unions_entries(tmp_path):
    j1 = write_json(tmp_path / "1.json", {"h1": {"product": "p1"}})
    j2 = write_json(tmp_path / "2.json", {"h2": {"product": "p2"}})
    assert merge_bulk.merge_jsons([j1, j2]) == {"h1": {"product": "p1"}, "h2": {"product": "p2"}}


def test_merge_jsons_later_file_wins_on_conflict(tmp_path):
    j1 = write_json(tmp_path / "1.json", {"h1": {"product": "old"}})
    j2 = write_json(tmp_path / "2.json", {"h1": {"product": "new"}})
    assert merge_bulk.merge_jsons([j1, j2]) == {"h1": {"product": "new"}}


def test_merge_jsons_empty_input():
    assert merge_bulk.merge_jsons([]) == {}
