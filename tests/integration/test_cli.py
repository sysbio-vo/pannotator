"""Run every bin/ script as a CLI, with the exact flags used in modules/*.nf."""

import pytest
import utils as ut
from conftest import (
    PROT_A,
    PROT_B,
    PROT_C,
    make_annotation,
    make_cds,
    md5,
    read_json,
    read_pickle,
    run_script,
    write_fasta,
    write_json,
    write_pickle,
)

# ---------------------------------------------------------------------------
# manage_pkls.py  (FIND_CDS, FIND_RNAS, SORF_EXTRA)
# ---------------------------------------------------------------------------


def test_manage_pkls_batch_then_unbatch(tmp_path):
    s1 = write_pickle(tmp_path / "s1.cds-only.pkl", {"features": [make_cds(PROT_A, "s1_1")]})
    s2 = write_pickle(tmp_path / "s2.cds-only.pkl", {"features": [make_cds(PROT_B, "s2_1")]})

    proc = run_script(
        "manage_pkls.py", "batch", "--sample-ids", "s1,s2", "--output", tmp_path / "b.pkl", s1, s2, cwd=tmp_path
    )
    assert "Batched 2 samples" in proc.stdout
    assert set(read_pickle(tmp_path / "b.pkl")) == {"s1", "s2"}

    proc = run_script(
        "manage_pkls.py",
        "unbatch",
        "--input",
        tmp_path / "b.pkl",
        "--out-dir",
        tmp_path / "un",
        "--suffix",
        ".cds.pkl",
        "--manifest",
        tmp_path / "m.tsv",
    )
    assert "Unbatched 2 samples" in proc.stdout
    assert read_pickle(tmp_path / "un" / "s1.cds.pkl") == read_pickle(s1)
    assert read_pickle(tmp_path / "un" / "s2.cds.pkl") == read_pickle(s2)
    assert (tmp_path / "m.tsv").read_text().splitlines()[0] == "sample_id\tpath"


def test_manage_pkls_batch_id_count_mismatch_fails(tmp_path):
    s1 = write_pickle(tmp_path / "s1.pkl", {})
    proc = run_script(
        "manage_pkls.py", "batch", "--sample-ids", "s1,s2", "--output", tmp_path / "b.pkl", s1, check=False
    )
    assert proc.returncode != 0
    assert "Mismatch" in proc.stderr


def test_manage_pkls_requires_subcommand():
    proc = run_script("manage_pkls.py", check=False)
    assert proc.returncode == 2


# ---------------------------------------------------------------------------
# parse_annotation_json.py / merge_bulk_json_annotations.py  (ANNOTATE_PROTEINS)
# ---------------------------------------------------------------------------


def test_parse_annotation_json_cli(tmp_path):
    bakta_json = write_json(
        tmp_path / "unique_proteins_annotation.json",
        {"features": [make_annotation(PROT_A, "l1"), make_annotation(PROT_B, "l2")]},
    )
    run_script("parse_annotation_json.py", "-a", bakta_json, "-o", tmp_path / "bulk.json")
    assert set(read_json(tmp_path / "bulk.json")) == {md5(PROT_A), md5(PROT_B)}


def test_merge_bulk_json_annotations_cli(tmp_path):
    j1 = write_json(tmp_path / "a.json", {"h1": {"product": "p1"}})
    j2 = write_json(tmp_path / "b.json", {"h2": {"product": "p2"}})
    run_script("merge_bulk_json_annotations.py", "-i", j1, j2, "--out", tmp_path / "merged.json")
    assert read_json(tmp_path / "merged.json") == {"h1": {"product": "p1"}, "h2": {"product": "p2"}}


# ---------------------------------------------------------------------------
# propagate_mmseqs_annotations.py  (EXTEND_ANNOTATIONS)
# ---------------------------------------------------------------------------


@pytest.fixture
def clustering(tmp_path):
    """MMseqs2 easy-linclust style output: rep -> members (rep includes itself)."""
    tsv = tmp_path / "cluster.tsv"
    tsv.write_text("rep_b\trep_b\nrep_b\tmem_c\nrep_a\trep_a\nrep_x\tmem_y\n")
    fasta = write_fasta(
        tmp_path / "all_seqs.fasta",
        {"rep_b": PROT_B, "mem_c": PROT_C, "rep_a": PROT_A, "rep_x": "MXXXX", "mem_y": "MYYYY"},
    )
    annotations = write_json(
        tmp_path / "bulk.json",
        {md5(PROT_B): make_annotation(PROT_B, "rep_b"), md5(PROT_A): make_annotation(PROT_A, "rep_a")},
    )
    return tsv, fasta, annotations


def test_propagate_adds_member_entries_with_trace(tmp_path, clustering):
    tsv, fasta, annotations = clustering
    out = tmp_path / "nested" / "bulk_protein_annotations_extended.json"

    proc = run_script(
        "propagate_mmseqs_annotations.py",
        "--tsv",
        tsv,
        "--fasta",
        fasta,
        "--json-in",
        annotations,
        "--json-out",
        out,
        "--add-trace",
    )
    assert "Processed 4 pairs, added 1 annotations" in proc.stdout

    result = read_json(out)
    # originals untouched; rep_x has no annotation so mem_y is not added
    assert set(result) == {md5(PROT_A), md5(PROT_B), md5(PROT_C)}
    member = result[md5(PROT_C)]
    assert member["locus"] == "mem_c"
    assert member["aa"] == PROT_C
    assert member["length"] == len(PROT_C)
    assert member["product"] == "ABC transporter"
    assert member["cluster_rep_locus"] == "rep_b"
    assert member["cluster_rep_aa_hexdigest"] == md5(PROT_B)


def test_propagate_without_trace(tmp_path, clustering):
    tsv, fasta, annotations = clustering
    out = tmp_path / "ext.json"
    run_script(
        "propagate_mmseqs_annotations.py", "--tsv", tsv, "--fasta", fasta, "--json-in", annotations, "--json-out", out
    )
    assert "cluster_rep_locus" not in read_json(out)[md5(PROT_C)]


# ---------------------------------------------------------------------------
# merge_annotations_into_pkl.py  (MERGE_ANNOTATIONS)
# ---------------------------------------------------------------------------


def test_merge_annotations_into_pkl_cli(tmp_path):
    pkl = write_pickle(
        tmp_path / "batch_0.cds-only.pkl", {"s1": {"features": [make_cds(PROT_A, "s1_1")]}, "s2": {"features": []}}
    )
    ann = write_json(tmp_path / "bulk.json", {md5(PROT_A): make_annotation(PROT_A, "rep")})

    proc = run_script(
        "merge_annotations_into_pkl.py",
        "--pickle_in",
        pkl,
        "--annotations",
        ann,
        "--pickle_out",
        tmp_path / "annotated_pkl",
    )
    assert "[s1] CDS features: 1, annotated: 1, missing: 0" in proc.stdout

    out = read_pickle(tmp_path / "annotated_pkl" / "batch_0.cds-annotated.pkl")
    assert out["s1"]["features"][0]["product"] == "ABC transporter"


# ---------------------------------------------------------------------------
# lookup_auxiliary_annotations.py  (ANNOTATE_WITH_AUX_DB)
# ---------------------------------------------------------------------------


@pytest.mark.bakta
@pytest.mark.parametrize("db_name", ["aux.json", "aux.json.gz", "aux.pkl"])
def test_lookup_auxiliary_annotations_cli(tmp_path, db_name):
    pytest.importorskip("bakta")
    from bakta.constants import CDS_NOT_TRUNCATED

    aux = tmp_path / db_name
    ut.dump_pangenome({md5(PROT_A): make_annotation(PROT_A, "old")}, aux)
    fa = write_fasta(
        tmp_path / "rep.faa", {"l_a": PROT_A, "l_b": PROT_B}, {"l_a": CDS_NOT_TRUNCATED, "l_b": CDS_NOT_TRUNCATED}
    )

    proc = run_script(
        "lookup_auxiliary_annotations.py",
        "--auxiliary_db",
        aux,
        "--proteins_fa",
        fa,
        "--out",
        tmp_path / "auxiliary_annotations.json",
        "--remaining_proteins_filename",
        tmp_path / "proteins_to_annotate.fa",
    )
    assert "Saved 1 records" in proc.stdout
    assert set(read_json(tmp_path / "auxiliary_annotations.json")) == {md5(PROT_A)}
    remaining = (tmp_path / "proteins_to_annotate.fa").read_text()
    assert ">l_b" in remaining and ">l_a" not in remaining


# ---------------------------------------------------------------------------
# generate_auxiliary_db.py  (EXTEND_OR_GENERATE_AUXILIARY_DB)
# ---------------------------------------------------------------------------


@pytest.fixture
def auxdb_inputs(tmp_path):
    cds = write_pickle(
        tmp_path / "batch_0.cds-annotated.pkl",
        {"s1": {"features": [make_cds(PROT_A, "s1_1", product="pseudo-checked A", hypothetical=False)]}},
    )
    sorf = write_pickle(
        tmp_path / "batch_0.sorf-extra.pkl",
        {"s1": {"features": [make_cds("MKL", "s1_9", type="sorf", product="small protein")]}},
    )
    bulk = write_json(tmp_path / "bulk.json", {md5(PROT_B): make_annotation(PROT_B, "rep_b")})
    return cds, sorf, bulk


def _run_generate(tmp_path, cds, sorf, bulk, aux_in, out):
    # flags exactly as in modules/generate_auxiliary_db.nf
    return run_script(
        "generate_auxiliary_db.py",
        "--cds_annotation_pickles",
        cds,
        "--sorf_annotation_pickles",
        sorf,
        "--auxiliary_db",
        aux_in,
        "--bulk_annotation_before_filtering",
        bulk,
        "--updated_db_out",
        out,
        cwd=tmp_path,
    )


@pytest.mark.bakta
def test_generate_auxiliary_db_creates_new_db(tmp_path, auxdb_inputs):
    pytest.importorskip("bakta")
    cds, sorf, bulk = auxdb_inputs
    out = tmp_path / "aux_out.json"

    _run_generate(tmp_path, cds, sorf, bulk, tmp_path / "does_not_exist.json", out)

    db = read_json(out)
    assert set(db) == {md5(PROT_A), md5(PROT_B), md5("MKL")}
    assert db[md5(PROT_A)]["product"] == "pseudo-checked A"
    assert db[md5("MKL")]["type"] == "sorf"


@pytest.mark.bakta
def test_generate_auxiliary_db_extends_existing_db(tmp_path, auxdb_inputs):
    pytest.importorskip("bakta")
    cds, sorf, bulk = auxdb_inputs
    existing = tmp_path / "aux_in.json.gz"
    ut.dump_pangenome(
        {
            "old_hash": {"aa": "MOLD", "type": "cds", "db_xrefs": []},
            md5(PROT_B): {"aa": PROT_B, "type": "cds", "db_xrefs": [], "product": "stale"},
        },
        existing,
    )
    out = tmp_path / "aux_out.json.gz"

    proc = _run_generate(tmp_path, cds, sorf, bulk, existing, out)
    assert "Updating existing auxiliary DB" in proc.stdout

    db = ut.load_pangenome(out)
    assert "old_hash" in db  # existing entries are kept
    assert db[md5(PROT_B)]["product"] == "ABC transporter"  # fresh annotations win
    assert md5(PROT_A) in db
