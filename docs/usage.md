# Usage

## Basic run

```bash
pannotator --indir /path/to/assemblies/ --outdir /path/to/output/ -profile docker
```

The final annotations are written to `--outdir` (default `./pannotator_results`). See [Output](output.md).

## Input

Give the input with **either** `--indir` or `--manifest`. If you give both, or neither, the pipeline stops before running anything.

=== "Directory (`--indir`)"

    A directory of assemblies in FASTA format. Files may be gzipped.

    ```bash
    pannotator --indir /path/to/assemblies/ --outdir out/ -profile docker
    ```

    By default every file in the directory is used. To use only some of them, set `--infile_extension`:

    ```bash
    pannotator --indir /path/to/assemblies/ --infile_extension .fasta --outdir out/ -profile docker
    ```

=== "Manifest (`--manifest`)"

    A CSV file with a header row and the columns `ID,assembly`. Each `assembly` must be the full path to one FASTA file, optionally gzipped. Directories are not accepted, and `--infile_extension` has no effect.

    ```csv
    ID,assembly
    sample1,/path/to/assemblies/sample1.fasta
    sample2,/path/to/assemblies/sample2.fasta.gz
    ```

    ```bash
    pannotator --manifest /path/to/manifest.csv --outdir out/ -profile docker
    ```

### Sample IDs

Each genome's output files (`<sample>.gff3` and so on) are named after its sample ID:

- With `--indir`, the ID is the file name up to its first dot. `sample1.fasta.gz` becomes `sample1`, and `E.coli_K12.fasta` becomes `E`.
- With `--manifest`, the ID is taken from the `ID` column, whatever the file is called.

Sample IDs must be unique within a run. If your file names contain dots, use a manifest to set the IDs explicitly.

## Batching

Genomes are processed in batches of `--batch_size` (default `250`). Per-genome steps such as CDS prediction, RNA prediction and the final short-ORF search run once per batch. This keeps the number of jobs and intermediate files manageable when you annotate thousands of genomes.

- The default resource settings in `nextflow.config` are tuned for `--batch_size 250`. If you change it a lot, adjust the process memory and time limits to match.
- Pseudogene detection runs on groups of `--batch_of_batches_size` batches (default `20`). Larger values increase the memory that step needs.
- By default the final GFF3 files are bundled into one `.gff3.tar.gz` per batch. Set `--bundle_annotations false` to publish individual files instead. At scale, this produces a very large number of files.

## Reusing annotations across runs

Annotating the representative proteins is the most expensive step. To avoid repeating it, save the annotations to a pangenome index (a JSON file) and pass it to later runs with `--auxiliary_db`:

```bash
pannotator --indir /path/to/assemblies/ --outdir /path/to/output/ \
    --bakta_db /path/to/bakta_db --auxiliary_db /path/to/pangenome_index.json
```

- **If the index doesn't exist yet,** the run annotates as usual and writes a new index to `<outdir>/auxiliary_db/`.
- **If the index exists,** CDS annotations are taken from it, and only proteins that aren't in the index are annotated with Bakta.
- **To also add this run's annotations to an existing index,** add `--extend_auxdb`:

```bash
pannotator --indir /path/to/assemblies/ --outdir /path/to/output/ \
    --bakta_db /path/to/bakta_db --auxiliary_db /path/to/pangenome_index.json --extend_auxdb
```

!!! note
    The updated index is written to `<outdir>/auxiliary_db/` with the same filename as the input index. The input index is not overwritten.

## Expert annotation sources

Bakta's expert systems are available through two options:

- `--user_proteins proteins.faa`: trusted protein sequences used to annotate CDSs (Bakta `--proteins`).
- `--user_hmms profiles.hmm`: HMMER profiles used to annotate CDSs (Bakta `--hmms`).

```bash
pannotator --indir assemblies/ --outdir out/ -profile docker \
    --user_proteins expert_proteins.faa --user_hmms custom.hmm
```

## Bakta options

- `--bakta_db_type full` uses the full Bakta database and turns on pseudogene detection.
- `--compliant true` writes INSDC-compliant output for ENA or GenBank submission (Bakta `--compliant`).
- `--bakta_args "..."` passes extra arguments straight to Bakta.

## Resuming a run

Pannotator is a standard Nextflow pipeline, so you can resume an interrupted or modified run with `-resume`. Steps that already finished are taken from the cache:

```bash
pannotator --indir assemblies/ --outdir out/ -profile docker -resume
```

## Debugging

`--save_intermediate true` publishes intermediate files to `--outdir`: per-batch CDS and RNA predictions, pickles, clustering results and raw annotations. These are listed in [Output](output.md#optional-intermediate-output-files).

!!! warning
    `--save_intermediate` is meant for small runs. At scale it can produce a very large number of files.
