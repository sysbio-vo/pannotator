"""End-to-end run of main.nf on two tiny genomes with real Bakta + MMseqs2.

Opt-in (`pytest --run-e2e`). Needs:
  * `bakta` and `mmseqs` on PATH (e.g. `conda activate pannotator`), or a -profile that provides them
  * a Bakta DB: $PANNOTATOR_TEST_BAKTA_DB, falling back to ./bakta_db/db-light
Optional: $PANNOTATOR_TEST_PROFILE (default: standard).

Fixture (tests/data/assemblies): genome_A = one 25 kb region of a public assembly;
genome_B = the same region (gzipped input) plus a second 10 kb region. Genes shared by
both genomes must receive identical annotations - the core promise of
cluster-then-propagate annotation.
"""

import gzip
import os
import shutil
import sys
import tarfile
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
from nf import describe, run_nextflow  # noqa: E402

pytestmark = [pytest.mark.nextflow, pytest.mark.e2e]

PROFILE = os.environ.get("PANNOTATOR_TEST_PROFILE", "standard")


@pytest.fixture(scope="module")
def bakta_db(request):
    root = Path(request.config.rootpath)
    db = Path(os.environ.get("PANNOTATOR_TEST_BAKTA_DB", root / "bakta_db" / "db-light"))
    if not (db / "version.json").exists():
        pytest.skip(f"no Bakta DB at {db} (set PANNOTATOR_TEST_BAKTA_DB)")
    return db


@pytest.fixture(scope="module", autouse=True)
def tools_available():
    if PROFILE == "standard":
        missing = [t for t in ("bakta", "bakta_proteins", "mmseqs") if shutil.which(t) is None]
        if missing:
            pytest.skip(f"not on PATH: {missing} (activate the pannotator env or set PANNOTATOR_TEST_PROFILE)")


def parse_gff3(text: str) -> list[dict]:
    feats = []
    for line in text.splitlines():
        if line.startswith("##FASTA"):
            break
        if not line or line.startswith("#"):
            continue
        cols = line.split("\t")
        if len(cols) != 9:
            continue
        attrs = dict(kv.split("=", 1) for kv in cols[8].split(";") if "=" in kv)
        feats.append(
            {
                "seqid": cols[0],
                "type": cols[2],
                "start": int(cols[3]),
                "end": int(cols[4]),
                "strand": cols[6],
                **attrs,
            }
        )
    return feats


def run_pipeline(tmp_path, repo_root, bakta_db, *extra):
    outdir = tmp_path / "results"
    proc = run_nextflow(
        repo_root / "main.nf",
        tmp_path,
        "-profile",
        PROFILE,
        "-c",
        Path(__file__).resolve().parent / "e2e.config",
        "--indir",
        repo_root / "tests" / "data" / "assemblies",
        "--bakta_db",
        bakta_db,
        "--outdir",
        outdir,
        *extra,
        timeout=3 * 3600,
    )
    assert proc.returncode == 0, describe(proc)
    return outdir


@pytest.fixture(scope="module")
def unbundled_run(tmp_path_factory, bakta_db):
    tmp = tmp_path_factory.mktemp("e2e_unbundled")
    repo_root = Path(__file__).resolve().parents[2]
    outdir = run_pipeline(tmp, repo_root, bakta_db, "--bundle_annotations", "false", "--batch_size", "2")
    return outdir


def load_gffs(outdir: Path) -> dict[str, list[dict]]:
    final = outdir / "final_annotations"
    return {p.stem: parse_gff3(p.read_text()) for p in sorted(final.glob("*.gff3"))}


def test_one_gff3_per_genome(unbundled_run):
    final = unbundled_run / "final_annotations"
    assert sorted(p.name for p in final.glob("*.gff3")) == ["genome_A.gff3", "genome_B.gff3"]
    assert not list(final.glob("*.gff3.tar.gz"))


def test_cdss_are_predicted_and_annotated(unbundled_run):
    gffs = load_gffs(unbundled_run)
    for sample, feats in gffs.items():
        cds = [f for f in feats if f["type"] == "CDS"]
        assert len(cds) >= 10, f"{sample}: only {len(cds)} CDS"
        # functional annotation actually happened (not everything is hypothetical)
        named = [f for f in cds if "hypothetical" not in f.get("product", "hypothetical")]
        assert len(named) / len(cds) > 0.3, f"{sample}: only {len(named)}/{len(cds)} CDS have a product"
        assert all(f.get("locus_tag") for f in cds)


def test_genome_b_has_more_features_than_a(unbundled_run):
    gffs = load_gffs(unbundled_run)
    cds = {s: [f for f in fs if f["type"] == "CDS"] for s, fs in gffs.items()}
    assert {f["seqid"] for f in cds["genome_B"]} == {"contig_1", "contig_2"}
    assert len(cds["genome_B"]) > len(cds["genome_A"])


def test_shared_region_is_annotated_identically(unbundled_run):
    """contig_1 is the same sequence in both genomes.

    Gene *calls* may differ slightly (Pyrodigal trains on each whole genome, and genome_B
    is longer), but every CDS called at the same coordinates encodes the same protein and
    must therefore carry exactly the same annotation.
    """
    gffs = load_gffs(unbundled_run)

    def contig1_cds(sample):
        return {
            (f["start"], f["end"], f["strand"]): (f.get("product"), f.get("gene"), f.get("Dbxref"))
            for f in gffs[sample]
            if f["type"] == "CDS" and f["seqid"] == "contig_1"
        }

    a, b = contig1_cds("genome_A"), contig1_cds("genome_B")
    shared = a.keys() & b.keys()
    assert len(shared) >= 0.8 * max(len(a), len(b)), f"only {len(shared)} of {len(a)}/{len(b)} CDS calls shared"
    mismatched = {loc: (a[loc], b[loc]) for loc in shared if a[loc] != b[loc]}
    assert not mismatched


@pytest.mark.xfail(
    strict=True,
    reason="SORF_EXTRA bundles genomes as '<id>.fa' (modules/find_sorf_extra.nf), so the default "
    "bundled mode fails for inputs named *.fasta / *.fna / *.fa.gz",
)
def test_bundled_output(tmp_path, bakta_db):
    """Default mode: per-batch tar.gz of GFF3s instead of individual files."""
    repo_root = Path(__file__).resolve().parents[2]
    outdir = run_pipeline(tmp_path, repo_root, bakta_db, "--batch_size", "1")

    final = outdir / "final_annotations"
    tarballs = sorted(p.name for p in final.glob("*.gff3.tar.gz"))
    # batch_size 1 -> one batch per genome, tagged with the genome id
    assert tarballs == ["genome_A.gff3.tar.gz", "genome_B.gff3.tar.gz"]
    with tarfile.open(final / "genome_B.gff3.tar.gz") as tar:
        assert tar.getnames() == ["genome_B.gff3"]
        gff = tar.extractfile("genome_B.gff3").read().decode()
    assert any(f["type"] == "CDS" for f in parse_gff3(gff))
    assert not list(final.glob("*.gff3"))


def test_fixture_is_what_the_tests_assume(repo_root):
    """Guard against someone editing the fixture and silently weakening the tests above."""
    a = (repo_root / "tests/data/assemblies/genome_A.fasta").read_text()
    with gzip.open(repo_root / "tests/data/assemblies/genome_B.fasta.gz", "rt") as fh:
        b = fh.read()

    def seqs(text):
        out, cur = {}, None
        for line in text.splitlines():
            if line.startswith(">"):
                cur = line[1:].split()[0]
                out[cur] = ""
            else:
                out[cur] += line.strip()
        return out

    sa, sb = seqs(a), seqs(b)
    assert list(sa) == ["contig_1"] and list(sb) == ["contig_1", "contig_2"]
    assert sa["contig_1"] == sb["contig_1"]
