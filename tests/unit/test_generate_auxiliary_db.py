import pytest
from conftest import PROT_A, PROT_B, make_cds, md5, write_pickle

pytestmark = pytest.mark.bakta
pytest.importorskip("bakta")

import bakta.constants as bc  # noqa: E402
import generate_auxiliary_db as gen  # noqa: E402


def test_feature_to_entry_keeps_only_cacheable_fields():
    feature = make_cds(
        PROT_A,
        "s1_1",
        start=1,
        stop=100,
        strand="+",
        nt="ATG",
        gene="abcA",
        product="ABC transporter",
        hypothetical=False,
        pfams=[{"id": "PF1"}],
    )
    entry = gen.sample_feature_to_annotation_entry(feature)

    assert entry["aa"] == PROT_A
    assert entry["type"] == "cds"
    assert entry["db_xrefs"] == []
    assert entry["gene"] == "abcA"
    assert entry["pfams"] == [{"id": "PF1"}]
    # genome-specific coordinates must not leak into the DB
    assert not {"start", "stop", "strand", "nt", "locus", "aa_hexdigest"} & entry.keys()


def test_feature_to_entry_requires_mandatory_fields():
    with pytest.raises(KeyError):
        gen.sample_feature_to_annotation_entry({"type": "cds", "aa": PROT_A})


def test_update_cds_annotation_adds_new_and_merges_existing(tmp_path):
    batch = {
        "s1": {
            "features": [
                make_cds(PROT_A, "s1_1", product="new product", pseudogene={"p": 1}),
                make_cds(PROT_B, "s1_2", product="B"),
                {"type": bc.FEATURE_T_RNA, "aa": "", "aa_hexdigest": "trna", "db_xrefs": []},
            ]
        }
    }
    pkl = write_pickle(tmp_path / "b.pkl", batch)
    db = {md5(PROT_A): {"aa": PROT_A, "type": "cds", "db_xrefs": ["x"], "expert": ["kept"]}}

    gen.update_cds_annotation([pkl], db)

    assert set(db) == {md5(PROT_A), md5(PROT_B)}  # tRNA skipped
    merged = db[md5(PROT_A)]
    assert merged["product"] == "new product"
    assert merged["pseudogene"] == {"p": 1}
    assert merged["expert"] == ["kept"]  # fields not present in the new feature survive
    assert merged["db_xrefs"] == []  # new values overwrite old ones
    assert db[md5(PROT_B)]["product"] == "B"


def test_update_cds_annotation_caches_sorfs_and_pseudogenes(tmp_path):
    batch = {
        "s1": {
            "features": [
                make_cds(PROT_A, "s1_1", type=bc.FEATURE_SORF),
                make_cds(PROT_B, "s1_2", type=bc.PSEUDOGENE),
            ]
        }
    }
    db = {}
    gen.update_cds_annotation([write_pickle(tmp_path / "b.pkl", batch)], db)
    assert {v["type"] for v in db.values()} == {bc.FEATURE_SORF, bc.PSEUDOGENE}
