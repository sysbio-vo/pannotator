# Pannotator tests

```
tests/
├── conftest.py          shared fixtures/helpers; puts bin/ on sys.path
├── unit/                pure-Python tests of every bin/*.py module (synthetic data, < 1 s)
├── integration/         bin/ scripts run as CLIs with the flags used in modules/*.nf,
│                        plus the full post-annotation chain (parse -> propagate -> merge)
├── workflow/            Nextflow-level tests
│   ├── harness/         small .nf drivers for testing subworkflows in isolation
│   ├── test_input_batching.py   DIR_PARSE / MANIFEST_PARSE / BATCHER (no tools needed)
│   ├── test_main_nf.py          --help, parameter validation, schema.json <-> nextflow.config
│   ├── test_pipeline_e2e.py     full pipeline on tests/data (opt-in, needs Bakta DB)
│   └── e2e.config               low-resource config used by the e2e test
├── data/assemblies/     two tiny genomes for the e2e test (see below)
└── tools/               standalone GFF3 comparison scripts (not collected by pytest)
```

## Running

```bash
conda activate pannotator         # bakta, biopython, mmseqs2
pip install pytest                # once

pytest                            # unit + integration + Nextflow harness tests (~1-2 min)
pytest tests/unit tests/integration   # Python only, no Nextflow (~2 s)
pytest -m "not nextflow"          # same, by marker
pytest --run-e2e                  # also run the full pipeline end-to-end
```

Markers (see `pytest.ini`):

| marker     | meaning                                                                  |
| ---------- | ------------------------------------------------------------------------ |
| `bakta`    | needs the `bakta` Python package; auto-skipped when it is not importable |
| `nextflow` | runs `nextflow`; auto-skipped when it is not on `PATH`                   |
| `e2e`      | full pipeline run; skipped unless `--run-e2e` is passed                  |

Nextflow tests export `NXF_SYNTAX_PARSER=v1` (as `nxf_bin/pannotator` does) and run in a
temporary launch/work directory, so they never write `work/` or `.nextflow*` into the repo.

### End-to-end tests

`pytest --run-e2e` runs `main.nf` on `tests/data/assemblies` twice (unbundled with
`--batch_size 2`, and bundled with `--batch_size 1`). It needs:

- `bakta`, `bakta_proteins` and `mmseqs` on `PATH` (the default `standard` profile uses
  whatever is on `PATH`), or `PANNOTATOR_TEST_PROFILE=docker|singularity|conda`;
- a Bakta DB in `PANNOTATOR_TEST_BAKTA_DB`, defaulting to `./bakta_db/db-light`.

The fixture: `genome_A.fasta` is a 25 kb region of the public assembly SAMEA6106922;
`genome_B.fasta.gz` holds the same region plus a separate 10 kb region of the same assembly
(gzipped, to cover compressed input). Because the shared region is identical, the test can
assert that both genomes get identical CDS calls and annotations there.

## Comparing full-size runs against a reference

`tests/tools/` keeps the scripts for comparing Pannotator GFF3 output with a reference
(e.g. plain Bakta) on real datasets. They are analysis tools, not tests, and need
`bcbio-gff` (`pip install bcbio-gff`):

```bash
python tests/tools/compare_gff3.py ref.gff3 pannotator.gff3
python tests/tools/compare_gff3.py --input-file pairs.tsv      # ref<TAB>test per line
python tests/tools/cds_search_similarity.py reference_dir/ test_dir/ verbose
```
