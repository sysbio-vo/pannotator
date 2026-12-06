"""DIR_PARSE / MANIFEST_PARSE / BATCHER, run through Nextflow without any tools."""

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
from nf import (  # noqa: E402
    HARNESS_DIR,
    describe,
    nextflow_log,
    parse_marked,
    run_nextflow,
)

pytestmark = pytest.mark.nextflow

HARNESS = HARNESS_DIR / "input_batching.nf"


@pytest.fixture
def assemblies(tmp_path):
    d = tmp_path / "assemblies"
    d.mkdir()
    for name in ["s1.fasta", "s2.fa.gz", "s3.fasta", "s4.fna", "notes.txt"]:
        (d / name).write_text(">c\nACGT\n")
    db = tmp_path / "db"
    db.mkdir()
    return d, db


def run_harness(tmp_path, *args):
    proc = run_nextflow(HARNESS, tmp_path, *args)
    assert proc.returncode == 0, describe(proc)
    return parse_marked(proc.stdout, "INFILE"), parse_marked(proc.stdout, "BATCH")


def test_dir_parse_strips_all_extensions_for_ids(tmp_path, assemblies):
    indir, db = assemblies
    infiles, _ = run_harness(tmp_path, "--indir", indir, "--bakta_db", db)
    by_id = {r["id"]: r for r in infiles}
    assert set(by_id) == {"s1", "s2", "s3", "s4", "notes"}
    assert by_id["s2"]["path"] == str(indir / "s2.fa.gz")


def test_dir_parse_honours_infile_extension(tmp_path, assemblies):
    indir, db = assemblies
    infiles, _ = run_harness(tmp_path, "--indir", indir, "--infile_extension", ".fasta", "--bakta_db", db)
    assert sorted(r["id"] for r in infiles) == ["s1", "s3"]


def test_manifest_parse_uses_ids_from_manifest(tmp_path, assemblies):
    indir, db = assemblies
    manifest = tmp_path / "manifest.csv"
    manifest.write_text(f"ID,assembly\nsampleA,{indir / 's1.fasta'}\nsampleB,{indir / 's2.fa.gz'}\n")

    infiles, _ = run_harness(tmp_path, "--manifest", manifest, "--bakta_db", db)
    assert {r["id"]: r["path"] for r in infiles} == {
        "sampleA": str(indir / "s1.fasta"),
        "sampleB": str(indir / "s2.fa.gz"),
    }


@pytest.mark.parametrize(
    "row, message",
    [
        ("sampleA,/no/such/file.fasta", "Assembly file does not exist"),
        ("sampleA,{indir}", "is a directory"),
        (",{indir}/s1.fasta", "'ID' and 'assembly' fields are required"),
    ],
)
def test_manifest_parse_rejects_bad_rows(tmp_path, assemblies, row, message):
    indir, db = assemblies
    manifest = tmp_path / "manifest.csv"
    manifest.write_text("ID,assembly\n" + row.format(indir=indir) + "\n")

    proc = run_nextflow(HARNESS, tmp_path, "--manifest", manifest, "--bakta_db", db)
    assert proc.returncode != 0, describe(proc)
    assert message in proc.stdout + proc.stderr + nextflow_log(tmp_path)


def test_batcher_groups_assemblies_with_remainder(tmp_path, assemblies):
    indir, db = assemblies
    _, batches = run_harness(tmp_path, "--indir", indir, "--batch_size", 2, "--bakta_db", db)

    # 5 inputs in batches of 2 -> 2 + 2 + 1
    assert sorted(b["batch_id"] for b in batches) == [0, 1, 2]
    assert sorted(len(b["asm_ids"]) for b in batches) == [1, 2, 2]
    assert sorted(i for b in batches for i in b["asm_ids"]) == ["notes", "s1", "s2", "s3", "s4"]

    for b in batches:
        assert b["db"] == str(db)
        # ids, staged files and original paths stay aligned
        assert [Path(p).name for p in b["asm_paths"]] == b["files"]
        assert [f.split(".")[0] for f in b["files"]] == b["asm_ids"]
        # a single-genome (remainder) batch is tagged with the genome id, others with batch_<idx>
        expected_tag = b["asm_ids"][0] if len(b["asm_ids"]) == 1 else f"batch_{b['batch_id']}"
        assert b["tag"] == expected_tag


def test_batcher_remainder_batch(tmp_path, assemblies):
    indir, db = assemblies
    _, batches = run_harness(
        tmp_path, "--indir", indir, "--infile_extension", ".fasta", "--batch_size", 3, "--bakta_db", db
    )
    assert len(batches) == 1
    assert sorted(batches[0]["asm_ids"]) == ["s1", "s3"]


def test_batcher_single_genome_batch_is_tagged_with_its_id(tmp_path, assemblies):
    indir, db = assemblies
    _, batches = run_harness(
        tmp_path, "--indir", indir, "--infile_extension", ".fna", "--batch_size", 5, "--bakta_db", db
    )
    assert [(b["tag"], b["asm_ids"]) for b in batches] == [("s4", ["s4"])]
