"""Helpers for driving Nextflow from pytest."""

import json
import os
import subprocess
from pathlib import Path

HARNESS_DIR = Path(__file__).resolve().parent / "harness"


def run_nextflow(script: Path, work_root: Path, *args, timeout: int = 600, env: dict | None = None):
    """Run `nextflow run` in an isolated launch dir so .nextflow/ and work/ stay out of the repo."""
    launch = work_root / "launch"
    launch.mkdir(parents=True, exist_ok=True)
    full_env = os.environ.copy()
    full_env.setdefault("NXF_ANSI_LOG", "false")
    # same as nxf_bin/pannotator: the pipeline is written for the v1 (non-strict) parser
    full_env["NXF_SYNTAX_PARSER"] = "v1"
    if env:
        full_env.update(env)
    return subprocess.run(
        ["nextflow", "run", str(script), "-work-dir", str(work_root / "work"), *map(str, args)],
        cwd=launch,
        env=full_env,
        capture_output=True,
        text=True,
        timeout=timeout,
    )


def parse_marked(stdout: str, marker: str) -> list[dict]:
    """Collect `@@<MARKER> <json>` records printed with `.view()`.

    Recent Nextflow versions do not always put consecutive `view` outputs on
    separate lines, so split on the marker rather than on newlines.
    """
    records = []
    for chunk in stdout.split("@@")[1:]:
        tag, _, rest = chunk.partition(" ")
        if tag == marker:
            records.append(json.loads(rest.splitlines()[0]))
    return records


def nextflow_log(work_root: Path) -> str:
    """Errors raised inside operators (e.g. manifest validation) only reach .nextflow.log."""
    log = work_root / "launch" / ".nextflow.log"
    return log.read_text() if log.exists() else ""


def describe(proc: subprocess.CompletedProcess) -> str:
    return f"exit={proc.returncode}\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
