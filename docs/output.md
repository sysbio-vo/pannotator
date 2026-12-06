# Output

Results are written to `--outdir` (default `./pannotator_results`). The final per-genome GFF3 annotations are always published. Other files appear only with the options noted below.

Genomes are processed in batches of `--batch_size`, so most files are written once per batch (`batch_<n>`) rather than once per genome.

## Final annotations

=== "Bundled (default)"

    ```text
    pannotator_results/
    ├── final_annotations/
    │   ├── batch_1.gff3.tar.gz
    │   └── batch_2.gff3.tar.gz
    └── bakpack_reduced_annotations/
        ├── batch_1.reduced.json.tar.gz
        ├── batch_1.genomes.txt
        └── ...
    ```

    | Path                                                        | Description                                                                                                       |
    | ----------------------------------------------------------- | ----------------------------------------------------------------------------------------------------------------- |
    | `final_annotations/batch_<n>.gff3.tar.gz`                   | One `<sample>.gff3` per genome in the batch, with CDSs, RNA genes and short-ORF / extra features combined.       |
    | `bakpack_reduced_annotations/batch_<n>.reduced.json.tar.gz` | Reduced Bakta JSON annotations for the batch, packed with Bakpack. Written with `--bakpack_reduce_outfmt zipped` (the default). |
    | `bakpack_reduced_annotations/batch_<n>.reduced.json.dir/`   | The same data as individual `<sample>.reduced.json` files, written with `--bakpack_reduce_outfmt json`.          |
    | `bakpack_reduced_annotations/batch_<n>.genomes.txt`         | Original assembly paths of the genomes in the batch, one per line.                                                |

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
tar -xzf pannotator_results/final_annotations/batch_1.gff3.tar.gz
```

## Pangenome annotation index

With `--auxiliary_db`, the new or extended pangenome index is written to `auxiliary_db/<name>.json`, where `<name>` is the filename given to `--auxiliary_db`. See [Reusing annotations](usage.md#reusing-annotations-across-runs).

## Optional intermediate output files

These are published only with `--save_intermediate true` and are mainly useful for debugging.

| Path | Description |
| ---- | ----------- |
| `predicted_cds/batch_<n>.cds-only.faa`, `.cds-only.pkl` | CDS prediction for each batch. |
| `predicted_rnas/batch_<n>.rna-only.pkl` | RNA prediction for each batch. |
| `mmseqs_clustering_all_seqs.fasta` | All sequences that went into clustering. |
| `mmseqs_clustering_cluster.tsv` | Cluster membership (representative, member). |
| `mmseqs_clustering_rep_seq.fasta` | Cluster representatives. |
| `annotated_proteins_bakta/unique_proteins_annotation.json` | Bakta annotation of the representative proteins. |
| `bulk_protein_annotations.json` | Representative annotations reduced to a lookup keyed by protein hash. |
| `bulk_protein_annotations_extended.json` | The lookup extended to cluster members. Only written for non-`strict` clustering. |
| `predicted_cds_with_protein_function/annotated_pkl/batch_<n>.cds-annotated.pkl` | CDS features for each batch, with cluster annotations merged in. |
| `predicted_cds_with_pseudogenes/` | CDS features with pseudogenes. Only written with `--bakta_db_type full`. |
| `final_annotations/batch_<n>.sorf-extra.pkl` | Final features of every genome in the batch. |

The `mmseqs_clustering` prefix can be changed with `--mmseqs_clusterPrefix`.
