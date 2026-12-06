"""Shared pytest configuration and fixtures for the Pannotator test suite."""

import json
import os
import pickle
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parent.parent
BIN_DIR = REPO_ROOT / "bin"
TEST_DATA_DIR = Path(__file__).resolve().parent / "data"

# bin/ scripts import each other as top-level modules (e.g. `import utils as ut`)
if str(BIN_DIR) not in sys.path:
    sys.path.insert(0, str(BIN_DIR))


def pytest_addoption(parser):
    parser.addoption(
        "--run-e2e",
        action="store_true",
        default=False,
        help="Run end-to-end pipeline tests (needs bakta, mmseqs and a Bakta DB)",
    )


def pytest_collection_modifyitems(config, items):
    have_nextflow = shutil.which("nextflow") is not None
    run_e2e = config.getoption("--run-e2e")

    skip_nf = pytest.mark.skip(reason="nextflow is not on PATH")
    skip_e2e = pytest.mark.skip(reason="end-to-end tests are opt-in: pass --run-e2e")

    for item in items:
        if "nextflow" in item.keywords and not have_nextflow:
            item.add_marker(skip_nf)
        if "e2e" in item.keywords and not run_e2e:
            item.add_marker(skip_e2e)


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------


def run_script(script: str, *args, cwd: Path | None = None, check: bool = True) -> subprocess.CompletedProcess:
    """Run a bin/ script with the current interpreter, the way Nextflow calls it."""
    env = os.environ.copy()
    env["PYTHONPATH"] = os.pathsep.join(filter(None, [str(BIN_DIR), env.get("PYTHONPATH")]))
    proc = subprocess.run(
        [sys.executable, str(BIN_DIR / script), *map(str, args)],
        cwd=cwd,
        env=env,
        capture_output=True,
        text=True,
    )
    if check and proc.returncode != 0:
        raise AssertionError(f"{script} exited with {proc.returncode}\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}")
    return proc


def write_fasta(path: Path, records: dict[str, str], descriptions: dict[str, str] | None = None) -> Path:
    descriptions = descriptions or {}
    with open(path, "w") as fh:
        for rid, seq in records.items():
            desc = descriptions.get(rid)
            fh.write(f">{rid}{' ' + desc if desc else ''}\n")
            fh.write("".join(seq[i:][:60] + "\n" for i in range(0, len(seq), 60)))
    return path


def write_json(path: Path, data) -> Path:
    path.write_text(json.dumps(data))
    return path


def read_json(path: Path):
    return json.loads(Path(path).read_text())


def write_pickle(path: Path, data) -> Path:
    with open(path, "wb") as fh:
        pickle.dump(data, fh)
    return path


def read_pickle(path: Path):
    with open(path, "rb") as fh:
        return pickle.load(fh)


# ---------------------------------------------------------------------------
# synthetic Bakta-like data
# ---------------------------------------------------------------------------

PROT_A = "MKTAYIAKQRQISFVKSHFSRQ"
PROT_B = "MSEQNNTEMTFQIQRIYTKDIS"
PROT_C = "MSEQNNTEMTFQIQRIYTKDIA"  # one substitution away from PROT_B


def md5(seq: str) -> str:
    import hashlib

    return hashlib.md5(seq.encode("utf-8")).hexdigest()


def make_cds(aa: str, locus: str, **extra) -> dict:
    """A minimal feature as produced by `bakta --cds-only` (pre-annotation)."""
    feature = {
        "type": "cds",
        "locus": locus,
        "aa": aa,
        "aa_hexdigest": md5(aa),
        "hypothetical": True,
        "product": "hypothetical protein",
        "db_xrefs": [],
    }
    feature.update(extra)
    return feature


def make_annotation(aa: str, locus: str, **extra) -> dict:
    """A protein entry as produced by `bakta_proteins` / parse_annotation_json.py."""
    entry = {
        "type": "cds",
        "locus": locus,
        "aa": aa,
        "aa_hexdigest": md5(aa),
        "length": len(aa),
        "gene": "abcA",
        "product": "ABC transporter",
        "db_xrefs": ["UniRef:UniRef90_X"],
        "hypothetical": False,
    }
    entry.update(extra)
    return entry


@pytest.fixture
def repo_root() -> Path:
    return REPO_ROOT


@pytest.fixture
def test_data_dir() -> Path:
    return TEST_DATA_DIR
