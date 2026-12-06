import hashlib

import propagate_mmseqs_annotations as prop
from conftest import PROT_A, PROT_B, PROT_C, make_annotation


def test_md5_hexdigest_matches_hashlib():
    assert prop.md5_hexdigest(PROT_A) == hashlib.md5(PROT_A.encode()).hexdigest()


def test_md5_hexdigest_matches_bakta_hash():
    bakta_utils = __import__("pytest").importorskip("bakta.utils")
    assert prop.md5_hexdigest(PROT_A) == bakta_utils.calc_aa_hash(PROT_A)[1]


def test_iter_tsv_pairs_skips_comments_blanks_and_short_rows(tmp_path):
    tsv = tmp_path / "c.tsv"
    tsv.write_text("# header\nrep1\tmem1\n\nrep1\trep1\nlonely\nrep2\tmem2\textra\n")
    assert list(prop.iter_tsv_pairs(tsv)) == [("rep1", "mem1"), ("rep1", "rep1"), ("rep2", "mem2")]


def test_fasta_parser_returns_only_requested_loci(tmp_path):
    fa = tmp_path / "a.faa"
    fa.write_text(f">l1 desc\n{PROT_A[:10]}\n{PROT_A[10:]}\n>l2\n{PROT_B}\n>l3\n{PROT_C}\n")
    result = prop.fasta_parser(fa, {"l1", "l3"})
    assert result == {
        "l1": (PROT_A, prop.md5_hexdigest(PROT_A), len(PROT_A)),
        "l3": (PROT_C, prop.md5_hexdigest(PROT_C), len(PROT_C)),
    }


def test_fasta_parser_handles_last_record_and_blank_lines(tmp_path):
    fa = tmp_path / "a.faa"
    fa.write_text(f"\n>l1\n\n{PROT_A}\n\n")
    assert prop.fasta_parser(fa, {"l1"}) == {"l1": (PROT_A, prop.md5_hexdigest(PROT_A), len(PROT_A))}


def test_fasta_parser_header_without_sequence_is_skipped(tmp_path):
    fa = tmp_path / "a.faa"
    fa.write_text(f">empty\n>l1\n{PROT_A}\n")
    assert set(prop.fasta_parser(fa, {"empty", "l1"})) == {"l1"}


def test_clone_rep_annotation_strips_member_specific_fields():
    rep = make_annotation(PROT_A, "rep")
    clone = prop.clone_rep_annotation(rep)
    assert not {"locus", "aa", "length"} & clone.keys()
    assert clone["product"] == rep["product"]
    # the representative must not be mutated
    assert rep["locus"] == "rep" and rep["aa"] == PROT_A
