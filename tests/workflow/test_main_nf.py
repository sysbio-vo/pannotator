"""main.nf / nextflow.config: help, parameter validation and schema consistency.

These never launch a process: a dummy (existing) --bakta_db prevents the DB download.
"""

import json
import re
import subprocess
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
from nf import describe, run_nextflow  # noqa: E402

pytestmark = pytest.mark.nextflow

ANSI = re.compile(r"\x1b\[[0-9;]*m|\x1b\(B")


@pytest.fixture
def main_nf(repo_root):
    return repo_root / "main.nf"


@pytest.fixture
def dummy_db(tmp_path):
    db = tmp_path / "db-light"
    db.mkdir()
    return db


@pytest.fixture
def indir(tmp_path):
    d = tmp_path / "in"
    d.mkdir()
    (d / "s1.fasta").write_text(">c\nACGT\n")
    return d


def test_help_lists_documented_params(tmp_path, main_nf, dummy_db, repo_root):
    proc = run_nextflow(main_nf, tmp_path, "--help", "--bakta_db", dummy_db)
    assert proc.returncode == 0, describe(proc)
    out = ANSI.sub("", proc.stdout)

    schema = json.loads((repo_root / "schema.json").read_text())
    for group in schema["params"].values():
        for name in group:
            assert f"--{name}" in out, f"--{name} missing from --help"


@pytest.mark.parametrize(
    "args, message",
    [
        ([], "neither was given"),
        (["--indir", "{indir}", "--manifest", "{tmp}/m.csv"], "both were given"),
        (["--indir", "{indir}", "--bakpack_reduce_outfmt", "xml"], "--bakpack_outfmt must be one of zipped, json"),
    ],
    ids=["no-input", "both-inputs", "bad-bakpack-format"],
)
def test_invalid_parameters_fail_fast(tmp_path, main_nf, dummy_db, indir, args, message):
    args = [a.format(indir=indir, tmp=tmp_path) for a in args]
    proc = run_nextflow(main_nf, tmp_path, "--bakta_db", dummy_db, "--outdir", tmp_path / "out", *args)
    assert proc.returncode != 0, describe(proc)
    assert message in proc.stdout + proc.stderr
    # nothing was executed
    assert not (tmp_path / "work").exists() or not any((tmp_path / "work").iterdir())


def test_unknown_bakta_db_type_is_rejected(tmp_path, main_nf, indir):
    proc = run_nextflow(main_nf, tmp_path, "--indir", indir, "--bakta_db_type", "medium")
    assert proc.returncode != 0
    assert "Bakta database type medium is not recognised" in proc.stdout + proc.stderr


def _config_params(repo_root: Path, *extra) -> dict[str, str]:
    proc = subprocess.run(
        ["nextflow", "config", "-flat", str(repo_root), *extra],
        capture_output=True,
        text=True,
        env={**__import__("os").environ, "NXF_SYNTAX_PARSER": "v1"},
        timeout=300,
    )
    assert proc.returncode == 0, proc.stderr
    params = {}
    for line in proc.stdout.splitlines():
        if line.startswith("params."):
            key, _, value = line.partition(" = ")
            params[key.removeprefix("params.")] = value.strip().strip("'")
    return params


def test_every_schema_param_has_a_config_default(repo_root):
    params = _config_params(repo_root)
    schema = json.loads((repo_root / "schema.json").read_text())
    documented = {name for group in schema["params"].values() for name in group}
    missing = documented - params.keys()
    assert not missing, f"documented in schema.json but not defined in nextflow.config: {sorted(missing)}"


def test_strict_clustering_builds_identity_mmseqs_args(repo_root):
    params = _config_params(repo_root)
    assert params["mmseqs_clustering"] == "strict"
    assert params["mmseqs_args"] == "--min-seq-id 1.0 -c 1.0 --alignment-mode 3 --cov-mode 0"
    assert params["bakta_db"].endswith("/db-light")
