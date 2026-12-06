import merge_annotations_into_pkl as mrg
import pytest
from conftest import (
    PROT_A,
    PROT_B,
    make_annotation,
    make_cds,
    md5,
    read_pickle,
    write_json,
    write_pickle,
)


def test_feature_without_hexdigest_is_not_annotated():
    feature = {"type": "cds"}
    assert mrg.find_annotation(feature, {}) is False
    assert feature == {"type": "cds"}


def test_feature_missing_from_annotations_is_untouched():
    feature = make_cds(PROT_A, "s1_1")
    before = dict(feature)
    assert mrg.find_annotation(feature, {md5(PROT_B): make_annotation(PROT_B, "x")}) is False
    assert feature == before


def test_non_hypothetical_annotation_copies_fields_and_drops_hypothetical_flag():
    feature = make_cds(PROT_A, "s1_1")
    ann = make_annotation(
        PROT_A,
        "rep_locus",
        genes=["abcA", "abcB"],
        pfams=[{"id": "PF00005"}],
        pscc={"id": "c1"},
        pseudogene={"x": 1},
        hypothetical_but_not_pseudogene=True,
        ups={"id": "should-not-be-copied"},
    )

    assert mrg.find_annotation(feature, {md5(PROT_A): ann}) is True

    assert feature["gene"] == "abcA"
    assert feature["genes"] == ["abcA", "abcB"]
    assert feature["product"] == "ABC transporter"
    assert feature["db_xrefs"] == ["UniRef:UniRef90_X"]
    assert feature["pfams"] == [{"id": "PF00005"}]
    assert feature["pscc"] == {"id": "c1"}
    assert feature["pseudogene"] == {"x": 1}
    assert feature["hypothetical_but_not_pseudogene"] is True
    assert "hypothetical" not in feature
    # ups/ips/psc/seq_stats are only carried over for hypothetical proteins
    assert "ups" not in feature
    # the feature keeps its own identity
    assert feature["locus"] == "s1_1"
    assert feature["aa"] == PROT_A


def test_hypothetical_annotation_copies_sequence_evidence():
    feature = make_cds(PROT_A, "s1_1")
    ann = make_annotation(
        PROT_A,
        "rep",
        hypothetical=True,
        product="hypothetical protein",
        seq_stats={"molecular_weight": 1.0},
        ups={"uniparc_id": "UPI1"},
        ips={"uniref100_id": "U100"},
        psc={"uniref90_id": "U90"},
    )
    assert mrg.find_annotation(feature, {md5(PROT_A): ann}) is True
    assert feature["hypothetical"] is True
    assert feature["seq_stats"] == {"molecular_weight": 1.0}
    assert feature["ups"] == {"uniparc_id": "UPI1"}
    assert feature["ips"] == {"uniref100_id": "U100"}
    assert feature["psc"] == {"uniref90_id": "U90"}


def test_annotate_sample_features_only_touches_cds(capsys):
    trna = {"type": "trna", "aa_hexdigest": md5(PROT_A), "product": "tRNA-Ala"}
    cds_hit = make_cds(PROT_A, "s1_1")
    cds_miss = make_cds(PROT_B, "s1_2")
    data = {"features": [trna, cds_hit, cds_miss]}

    mrg.annotate_sample_features("s1", data, {md5(PROT_A): make_annotation(PROT_A, "rep")})

    assert trna["product"] == "tRNA-Ala"
    assert cds_hit["product"] == "ABC transporter"
    assert cds_miss["product"] == "hypothetical protein"
    assert "[s1] CDS features: 2, annotated: 1, missing: 1" in capsys.readouterr().out


def test_annotate_sample_without_features(capsys):
    data = {"features": []}
    mrg.annotate_sample_features("s1", data, {})
    assert "No features found for sample s1" in capsys.readouterr().out


@pytest.fixture
def batch_pickle(tmp_path):
    batch = {
        "s1": {"features": [make_cds(PROT_A, "s1_1"), make_cds(PROT_B, "s1_2")]},
        "s2": {"features": [make_cds(PROT_A, "s2_1")]},
    }
    return write_pickle(tmp_path / "batch_0.cds-only.pkl", batch)


def test_process_input_pickle_renames_and_annotates_all_samples(tmp_path, batch_pickle):
    annotations = write_json(tmp_path / "ann.json", {md5(PROT_A): make_annotation(PROT_A, "rep")})
    out_dir = tmp_path / "annotated_pkl"
    out_dir.mkdir()

    mrg.process_input_pickle(batch_pickle, annotations, out_dir)

    out = read_pickle(out_dir / "batch_0.cds-annotated.pkl")
    assert set(out) == {"s1", "s2"}
    assert out["s1"]["features"][0]["product"] == "ABC transporter"
    assert out["s1"]["features"][1]["product"] == "hypothetical protein"
    assert out["s2"]["features"][0]["product"] == "ABC transporter"


def test_process_batch_empty_pickle_writes_nothing(tmp_path, capsys):
    empty = write_pickle(tmp_path / "empty.cds-only.pkl", {})
    out = tmp_path / "out.pkl"
    mrg.process_batch(empty, {}, out)
    assert not out.exists()
    assert "No samples found" in capsys.readouterr().out
