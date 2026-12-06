<div align="center" markdown>
![Pannotator logo](assets/pannotator.svg){ width="300" }
</div>

# Pannotator

Pannotator is a scalable, pangenome-based tool for annotating prokaryotic genomes. It is built to process collections of thousands of genomes.

It wraps [Bakta](https://github.com/oschwengers/bakta) to annotate protein-coding and ncRNA genes, and runs as a [Nextflow](https://www.nextflow.io/) workflow, so it is portable and gives reproducible results across compute environments.

Bakta normally annotates each genome on its own. Pannotator instead:

1. predicts coding sequences across the whole collection,
2. clusters the proteins by sequence identity with [MMseqs2](https://github.com/soedinglab/MMseqs2),
3. annotates one representative per cluster, and
4. propagates that annotation to every cluster member.

The expensive annotation step therefore scales with the number of distinct proteins rather than the number of genomes. Identical proteins also receive identical annotations across the whole pangenome.

## Features

- **Annotation per cluster, not per genome.** The costly protein search runs once per cluster representative.
- **Built to scale.** Genomes are processed in batches and outputs are bundled into archives, which keeps the number of files manageable for runs of thousands of genomes.
- **Annotations can be reused across runs.** A pangenome annotation index lets later runs skip proteins that were already annotated. See [Reusing annotations](usage.md#reusing-annotations-across-runs).
- **Configurable clustering.** Use exact-match clustering (the default) or identity-threshold clustering. See [Clustering](clustering.md).
- **Pseudogene detection** when you use the full Bakta database.
- **Bakta features remain available**, including expert protein and HMM files and INSDC-compliant output.
- **Portable.** Runs with Conda, Docker or Singularity, locally or on LSF clusters.

## Quick start

```bash
git clone --recurse-submodules https://github.com/sysbio-vo/pannotator.git
cd pannotator
export PATH="$PATH:$(pwd)/nxf_bin"

pannotator --indir /path/to/assemblies/ --outdir /path/to/output/ -profile docker
```

See [Installation](installation.md) and [Usage](usage.md) for details.

## Credits and affiliations

Pannotator is developed and maintained by:

- **Institute of Molecular Biology and Genetics of the NAS of Ukraine**: [Systems Biology Group](https://sysbio.org.ua/team)
- **Wellcome Sanger Institute**: [Parasites and Microbes Informatics](https://www.sanger.ac.uk/group/parasites-and-microbes-informatics/)

This work was supported by the Wellcome Trust.

Pannotator is licensed under the [GNU General Public License v3.0](https://github.com/sysbio-vo/pannotator/blob/main/LICENSE).
