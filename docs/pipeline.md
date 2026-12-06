# How it works

```mermaid
flowchart TD
    IN["Assemblies<br/>(#45;#45;indir or #45;#45;manifest)"] --> BATCH["Split into batches<br/>(#45;#45;batch_size)"]
    DB[("Bakta DB<br/>(downloaded if missing)")] -.-> BATCH
    BATCH --> CDS["CDS prediction<br/>bakta #45;#45;cds-only"]
    BATCH --> RNA["RNA prediction<br/>bakta #45;#45;rna-only"]
    CDS -->|"proteins from all batches"| CLUST["Clustering<br/>MMseqs2"]
    CLUST -->|representatives| AUX{"Existing<br/>annotation index?"}
    AUX -->|no| ANN["Annotate representatives<br/>bakta_proteins"]
    AUX -->|yes| LOOK["Look up known proteins,<br/>annotate only new ones"]
    ANN --> PROP{"strict<br/>clustering?"}
    LOOK --> PROP
    PROP -->|no| EXT["Propagate annotations<br/>to cluster members"]
    PROP -->|yes| MERGE
    EXT --> MERGE["Merge annotations into<br/>each batch's CDSs"]
    CDS -->|"CDS features"| MERGE
    MERGE --> FULL{"full DB?"}
    FULL -->|yes| PSEUDO["Pseudogene detection"]
    FULL -->|no| SORF
    PSEUDO --> SORF["Short-ORF / extra search<br/>bakta #45;#45;sorf-extra"]
    RNA --> SORF
    SORF --> OUT["Final GFF3<br/>+ reduced JSON (Bakpack)"]
    SORF -.->|"with #45;#45;auxiliary_db"| IDX["Write or extend<br/>annotation index"]
```

## Steps

1. **Bakta database setup.** If `--bakta_db` doesn't exist, a database of type `--bakta_db_type` is downloaded.
2. **Batching.** Assemblies are split into batches of `--batch_size`. The per-genome steps run once per batch.
3. **CDS prediction.** Bakta runs on each batch in `--cds-only` mode. It writes a protein FASTA and a pickled feature object for each assembly.
4. **Clustering.** Proteins from all genomes are pooled and clustered with MMseqs2, which gives one representative sequence per cluster. See [Clustering](clustering.md).
5. **Representative annotation.** Bakta annotates only the representative proteins (`bakta_proteins`). With an existing `--auxiliary_db`, known proteins are taken from the index and only the rest are annotated. The result is reduced to a lookup keyed by protein hash.
6. **Annotation propagation and merge.** With non-`strict` clustering, annotations are copied from each representative to all members of its cluster. Each genome's CDS features are then updated with the annotation for their protein.
7. **Pseudogene detection.** With `--bakta_db_type full`, pseudogenes are detected across the annotated CDSs, in groups of `--batch_of_batches_size` batches. This step is skipped for the `light` database.
8. **RNA prediction.** Bakta runs on each batch in `--rna-only` mode. This doesn't depend on the protein steps and runs in parallel with them.
9. **Short-ORF / extra search.** For each batch, Bakta combines the assemblies, their annotated CDSs and their RNA features in `--sorf-extra` mode to produce the final per-genome GFF3 and JSON.
10. **Output bundling.** GFF3 files are bundled into one archive per batch, and the JSON annotations are reduced with Bakpack.
11. **Index update.** With `--auxiliary_db` (a new index, or `--extend_auxdb`), the run's annotations are written back to the index for reuse.

## Why it scales

A per-genome pipeline runs the expensive protein search once for every CDS in every genome. Pannotator runs it once per cluster representative. Within a species, most proteins are shared between many genomes, so the number of distinct proteins grows much more slowly than the number of genomes, and the annotation cost grows with it.

Batching addresses the other bottleneck of large runs, which is the number of jobs and files. A run over 10,000 genomes with the default `--batch_size 250` produces 40 CDS jobs, 40 RNA jobs and 40 output archives, instead of tens of thousands of each.
