# Clustering

Coding sequences from all genomes are pooled into one FASTA file and clustered with [MMseqs2](https://github.com/soedinglab/MMseqs2). Only one representative per cluster is annotated, and its annotation is then applied to every member of the cluster.

## Default: exact matches

By default (`--mmseqs_clustering strict`), only identical proteins are clustered together:

```text
--min-seq-id 1.0 -c 1.0 --alignment-mode 3 --cov-mode 0
```

Every protein then receives exactly the annotation Bakta would have given it on its own. The only difference is that the annotation is computed once per unique sequence.

## Identity-threshold clustering

Two MMseqs2 options set how strict clustering is:

- **`--min-seq-id`**: the minimum pairwise sequence identity for two proteins to be clustered together. For example, `0.90` means 90% identity.
- **`-c`**: the required alignment coverage. When you cluster below 100% identity, `0.8` is the usual choice, as in UniRef-style clustering.

When clustering below 100% identity, the representative's annotation is copied to every cluster member, including members that are similar but not identical to the representative.

There are two ways to set these options.

=== "Individual options"

    Set `--mmseqs_clustering` to any value other than `strict`. The argument string is then built from `--mmseqs_min_seq_id`, `--mmseqs_min_coverage`, `--mmseqs_alignment_mode` and `--mmseqs_cov_mode`:

    ```bash
    pannotator --indir assemblies/ --outdir out/ -profile docker \
        --mmseqs_clustering custom \
        --mmseqs_min_seq_id 0.9 \
        --mmseqs_min_coverage 0.8
    ```

=== "Full argument string"

    Set `--mmseqs_args` directly. This overrides the individual options:

    ```bash
    pannotator --indir assemblies/ --outdir out/ -profile docker \
        --mmseqs_clustering custom \
        --mmseqs_args "--min-seq-id 0.95 -c 0.8 --alignment-mode 3"
    ```

!!! warning "Set `--mmseqs_clustering` too"
    Whether annotations are [propagated to cluster members](pipeline.md) depends on `--mmseqs_clustering`, not on `--mmseqs_args`. If you lower the identity threshold, also set `--mmseqs_clustering` to something other than `strict`. Otherwise members that aren't identical to their representative won't be annotated.

## Choosing the algorithm

`--mmseqs_command` selects the MMseqs2 clustering workflow:

| Command                   | Speed and memory                 | Sensitivity                    | Use when                                  |
| ------------------------- | -------------------------------- | ------------------------------ | ----------------------------------------- |
| `easy-linclust` (default) | Linear time, low memory          | May miss some distant matches  | Large collections                         |
| `easy-cluster`            | Slower, more memory              | Higher (compares more pairs)   | Sensitivity matters more than speed       |

For large collections, keep `easy-linclust`.
