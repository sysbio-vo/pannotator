# Installation

## Prerequisites

- [Nextflow](https://www.nextflow.io/docs/latest/install.html) `>= 21.04.0`
- One of the following to supply Bakta and MMseqs2:
    - [Docker](https://www.docker.com/)
    - [Singularity](https://sylabs.io/singularity/)
    - [Conda](https://docs.conda.io/)

You don't need to install the bioinformatics tools yourself. The container profiles pull the Bakta and MMseqs2 images automatically, and the `conda` profile builds an environment from `environment/pannotator.yaml`.

## Get the pipeline

Clone the repository with its submodules. Then add the `nxf_bin` directory to your `PATH`:

```bash
git clone --recurse-submodules https://github.com/sysbio-vo/pannotator.git
cd pannotator
echo "export PATH=\"\$PATH:$(pwd)/nxf_bin\"" >> ~/.bashrc
source ~/.bashrc
```

This gives you the `pannotator` command, a thin wrapper around `nextflow run main.nf`. Check that it works:

```bash
pannotator --help
```

!!! warning "Submodules"
    Pannotator uses a Git submodule (`lib/nextflowtool`) to render the `--help` message. If you cloned without `--recurse-submodules`, fetch it now:

    ```bash
    git submodule update --init --recursive
    ```

## Bakta database

Pannotator needs a [Bakta database](https://github.com/oschwengers/bakta#database). If none exists at `--bakta_db`, it downloads one of the type set by `--bakta_db_type` on the first run:

| Type    | Size     | Default location    | Notes                              |
| ------- | -------- | ------------------- | ---------------------------------- |
| `light` | ~1.3 GB  | `bakta_db/db-light` | Default. No pseudogene detection.  |
| `full`  | ~33.1 GB | `bakta_db/db`       | Enables pseudogene detection.      |

To reuse a database you already have, point Pannotator at it:

```bash
pannotator --indir assemblies/ --bakta_db /data/bakta/db -profile docker
```

Pannotator detects the database type from an existing database, so you only need `--bakta_db_type` when a download is needed.

## Execution profiles

Use Nextflow's `-profile` option to choose the executor and software environment:

| Profile       | Description                                                                          |
| ------------- | ------------------------------------------------------------------------------------ |
| `standard`    | Default. Runs locally with tools already on `PATH`.                                  |
| `docker`      | Runs locally in Docker containers.                                                   |
| `singularity` | Runs locally in Singularity containers.                                              |
| `conda`       | Runs locally in a Conda environment built from `environment/pannotator.yaml`.        |
| `sanger_lsf`  | Submits jobs to LSF with Singularity (Wellcome Sanger Institute farm).               |
| `conda_lsf`   | Same as `conda`, but submits jobs to LSF.                                            |

The `docker`, `singularity` and `conda` profiles are adapted from the [PaM generic base config](https://github.com/sanger-pathogens/nextflow-commons/blob/master/configs/nextflow.config).

!!! tip "Running on a cluster"
    On LSF you can set temporary disk requests per process with `--cds_temp`, `--rna_temp`, `--sorf_temp` and `--protannot_temp`. With `--scratch true`, selected processes run in the node-local `$TMPDIR`. See [Parameters](parameters.md).
