# Parameters

Pipeline parameters are passed with a double dash (`--batch_size 500`). Nextflow's own options use a single dash (`-profile`, `-resume`). Run `pannotator --help` to print the same list in your terminal.

!!! info "Generated from `schema.json`"
    The tables below are built from [`schema.json`](https://github.com/sysbio-vo/pannotator/blob/main/schema.json), the file that drives `pannotator --help`. To change a description, edit `schema.json` and both the help message and this page will update.

{{ schema_parameters }}

## Other parameters

These parameters are set in `nextflow.config` but are not yet listed in `schema.json`, so they don't appear in `pannotator --help`:

| Parameter                 | Default  | Description                                                                                                    |
| ------------------------- | -------- | -------------------------------------------------------------------------------------------------------------- |
| `--bakta_args`            | `""`     | Extra arguments passed through to Bakta.                                                                       |
| `--bakpack_reduce_outfmt` | `zipped` | Format of the reduced Bakpack JSON output: `zipped` (one `.tar.gz` per batch) or `json` (one directory of per-genome files per batch). |
| `--protannot_temp`        | `2000`   | Temporary disk space (MB) requested from LSF for bulk protein annotation.                                      |

## Nextflow options

Useful built-in Nextflow options:

| Option            | Description                                                                                   |
| ----------------- | --------------------------------------------------------------------------------------------- |
| `-profile <name>` | Execution and software environment. See [Execution profiles](installation.md#execution-profiles). |
| `-resume`         | Reuse cached results from a previous run.                                                     |
| `-c <file>`       | Load an extra config file, for example to override process resources.                        |
| `-work-dir <dir>` | Location of the Nextflow work directory (default `./work`).                                   |
| `-with-report`    | Write an HTML execution report.                                                               |
