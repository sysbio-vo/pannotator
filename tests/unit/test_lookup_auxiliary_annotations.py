import pytest
from conftest import PROT_A, PROT_B, PROT_C, make_annotation, md5, write_fasta

pytestmark = pytest.mark.bakta
pytest.importorskip("bakta")

import lookup_auxiliary_annotations as lookup  # noqa: E402
from bakta.constants import CDS_NOT_TRUNCATED  # noqa: E402


@pytest.fixture
def proteins_fa(tmp_path):
    return write_fasta(
        tmp_path / "rep.faa",
        {"l_a": PROT_A, "l_b": PROT_B, "l_c": PROT_C},
        {
            "l_a": f"{CDS_NOT_TRUNCATED} other",
            "l_b": "5-prime-truncated",
            "l_c": CDS_NOT_TRUNCATED,
        },
    )


def test_lookup_splits_known_and_remaining(proteins_fa):
    aux_db = {md5(PROT_A): make_annotation(PROT_A, "old_a"), md5(PROT_B): make_annotation(PROT_B, "old_b")}

    found, remaining = lookup.annotate_bulk_proteins_with_auxDB(proteins_fa, aux_db)

    # A: in DB + not truncated -> looked up
    assert found == {md5(PROT_A): aux_db[md5(PROT_A)]}
    # B: in DB but truncated -> must be re-annotated by Bakta
    # C: not in DB -> must be annotated by Bakta
    assert [r.id for r in remaining] == ["l_b", "l_c"]


def test_lookup_with_empty_db_returns_everything(proteins_fa):
    found, remaining = lookup.annotate_bulk_proteins_with_auxDB(proteins_fa, {})
    assert found == {}
    assert len(remaining) == 3
