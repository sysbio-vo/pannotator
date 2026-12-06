# Development

## Repository layout

```text
pannotator/
├── main.nf              entry workflow
├── nextflow.config      parameters, process resources, profiles
├── schema.json          parameter descriptions (drives --help and the docs)
├── subworkflows/        Nextflow subworkflows (CDS, clustering, annotation, ...)
├── modules/             Nextflow processes
├── bin/                 Python helper scripts called by processes
├── configs/             shared base config (PaM generic base)
├── environment/         Conda environment definitions
├── lib/nextflowtool/    submodule: help-message rendering
├── nxf_bin/pannotator   command-line wrapper around `nextflow run main.nf`
├── tests/               pytest suite (see Testing)
└── docs/                this documentation (MkDocs)
```

## Adding or changing a parameter

1. Set its default in the `params` block of `nextflow.config`.
2. Describe it in `schema.json`, in the right group. This adds it to `pannotator --help` and to the [Parameters](parameters.md) page.

The test suite checks that every parameter in `schema.json` has a default in `nextflow.config` and appears in `--help`.

## Code style

The repository uses [pre-commit](https://pre-commit.com/) with Black and isort (line length 120), flake8, Prettier and Talisman (secret detection):

```bash
pip install pre-commit
pre-commit install
```

## Building the documentation

The documentation is built with [MkDocs](https://www.mkdocs.org/) and the [Material](https://squidfunk.github.io/mkdocs-material/) theme:

```bash
pip install -r docs/requirements.txt
mkdocs serve          # live preview at http://127.0.0.1:8000
mkdocs build --strict # build into site/, failing on warnings
```

Pushes to `main` are deployed to GitHub Pages by `.github/workflows/docs.yml`. Pull requests build the site to check it but don't deploy it.

The parameter tables are generated at build time from `schema.json` by `docs/hooks/parameters.py`. The [Testing](testing.md) page is included from `tests/README.md`. Edit those source files rather than the rendered pages.

## Releasing

Versions are bumped with [bump-my-version](https://github.com/callowayproject/bump-my-version), which updates `nextflow.config` and `CITATION.cff`, commits and tags `v<version>`:

```bash
bump-my-version bump patch   # or minor / major
```
