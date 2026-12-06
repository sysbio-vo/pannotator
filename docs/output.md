# Output

Results are written to `--outdir` (default `./pannotator_results`). The final per-genome GFF3 annotations are always published. Other files appear only with the options noted below.

Genomes are processed in batches of `--batch_size`, so most files are written once per batch rather than once per genome. Batches are named `batch_0`, `batch_1`, and so on. A batch that holds a single genome, as with `--batch_size 1` or a final batch of one, is named after that sample instead (for example `sample1.gff3.tar.gz`). In the tables below, `<batch>` stands for this name.

## Final annotations

=== "Bundled (default)"

    ```text
    pannotator_results/
    ├── final_annotations/
    │   ├── batch_0.gff3.tar.gz
    │   └── batch_1.gff3.tar.gz
    └── bakpack_reduced_annotations/
        ├── batch_0.reduced.json.tar.gz
        ├── batch_0.genomes.txt
        └── ...
    ```

    | Path                                                        | Description                                                                                                       |
    | ----------------------------------------------------------- | ----------------------------------------------------------------------------------------------------------------- |
    | `final_annotations/<batch>.gff3.tar.gz`                   | One `<sample>.gff3` per genome in the batch, with CDSs, RNA genes and short-ORF / extra features combined.       |
    | `bakpack_reduced_annotations/<batch>.reduced.json.tar.gz` | One `<sample>.reduced.bakta.json` per genome in the batch, written by Bakpack with `--bakpack_reduce_outfmt zipped` (the default). |
    | `bakpack_reduced_annotations/<batch>.reduced.json.dir/`   | The same `<sample>.reduced.bakta.json` files, unpacked into a directory. Written with `--bakpack_reduce_outfmt json`.          |
    | `bakpack_reduced_annotations/<batch>.genomes.txt`         | Original assembly paths of the genomes in the batch, one per line.                                                |

=== "Unbundled (`--bundle_annotations false`)"

    ```text
    pannotator_results/
    └── final_annotations/
        ├── sample1.gff3
        ├── sample2.gff3
        └── SORFs_bakta/
            ├── sample1.json
            └── sample2.json
    ```

    | Path                                        | Description                                    |
    | ------------------------------------------- | ---------------------------------------------- |
    | `final_annotations/<sample>.gff3`           | Final annotation of each genome.               |
    | `final_annotations/SORFs_bakta/<sample>.json` | Full Bakta JSON annotation of each genome.   |

    !!! warning
        Every genome produces its own files. At scale this means a very large number of files.

To unpack one batch:

```bash
tar -xzf pannotator_results/final_annotations/batch_0.gff3.tar.gz
```

## Pangenome annotation index

With `--auxiliary_db`, the new or extended pangenome index is written to `auxiliary_db/<name>.json`, where `<name>` is the filename given to `--auxiliary_db`. See [Reusing annotations](usage.md#reusing-annotations-across-runs).

## Optional intermediate output files

These are published only with `--save_intermediate true` and are mainly useful for debugging.

| Path | Description |
| ---- | ----------- |
| `predicted_cds/<batch>.cds-only.faa`, `.cds-only.pkl` | CDS prediction for each batch. |
| `predicted_rnas/<batch>.rna-only.pkl` | RNA prediction for each batch. |
| `mmseqs_clustering_all_seqs.fasta` | All sequences that went into clustering. |
| `mmseqs_clustering_cluster.tsv` | Cluster membership (representative, member). |
| `mmseqs_clustering_rep_seq.fasta` | Cluster representatives. |
| `annotated_proteins_bakta/unique_proteins_annotation.json` | Bakta annotation of the representative proteins. |
| `bulk_protein_annotations.json` | Representative annotations reduced to a lookup keyed by protein hash. |
| `bulk_protein_annotations_extended.json` | The lookup extended to cluster members. Only written for non-`strict` clustering. |
| `predicted_cds_with_protein_function/annotated_pkl/<batch>.cds-annotated.pkl` | CDS features for each batch, with cluster annotations merged in. |
| `predicted_cds_with_pseudogenes/` | CDS features with pseudogenes. Only written with `--bakta_db_type full`. |
| `final_annotations/<batch>.sorf-extra.pkl` | Final features of every genome in the batch. |

The `mmseqs_clustering` prefix can be changed with `--mmseqs_clusterPrefix`.
