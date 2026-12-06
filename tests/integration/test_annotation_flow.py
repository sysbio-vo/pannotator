"""Chain the post-processing scripts in the same order as main.nf, on synthetic data.

    bakta_proteins JSON --parse_annotation_json--> bulk JSON
                        --propagate_mmseqs_annotations--> extended bulk JSON   (non-strict clustering)
                        --merge_annotations_into_pkl--> annotated CDS pickles

and check that every genome ends up with the annotation of its cluster representative.
"""

from conftest import (
    PROT_A,
    PROT_B,
    PROT_C,
    make_annotation,
    make_cds,
    md5,
    read_pickle,
    run_script,
    write_fasta,
    write_json,
    write_pickle,
)


def test_cluster_representative_annotations_reach_all_genomes(tmp_path):
    # --- FIND_CDS output: one batch, three genomes --------------------------------
    batch = {
        "g1": {"features": [make_cds(PROT_A, "g1_1"), make_cds(PROT_B, "g1_2")]},
        "g2": {"features": [make_cds(PROT_A, "g2_1"), make_cds(PROT_C, "g2_2")]},
        "g3": {"features": [make_cds("MUNCLUSTERED", "g3_1")]},
    }
    cds_pkl = write_pickle(tmp_path / "batch_0.cds-only.pkl", batch)

    # --- CLUSTER_SEQS output: PROT_C clusters with PROT_B (non-strict mode) -------
    tsv = tmp_path / "cluster.tsv"
    tsv.write_text("g1_1\tg1_1\ng1_1\tg2_1\ng1_2\tg1_2\ng1_2\tg2_2\n")
    all_seqs = write_fasta(
        tmp_path / "all_seqs.fasta", {"g1_1": PROT_A, "g2_1": PROT_A, "g1_2": PROT_B, "g2_2": PROT_C}
    )

    # --- ANNOTATE_PROTEINS output: bakta_proteins annotates representatives only --
    bakta_json = write_json(
        tmp_path / "unique_proteins_annotation.json",
        {
            "features": [
                make_annotation(PROT_A, "g1_1", gene="dnaA", product="chromosomal replication initiator"),
                make_annotation(PROT_B, "g1_2", gene="recA", product="recombinase A"),
            ]
        },
    )

    bulk = tmp_path / "bulk_protein_annotations.json"
    run_script("parse_annotation_json.py", "-a", bakta_json, "-o", bulk)

    extended = tmp_path / "bulk_protein_annotations_extended.json"
    run_script(
        "propagate_mmseqs_annotations.py",
        "--tsv",
        tsv,
        "--fasta",
        all_seqs,
        "--json-in",
        bulk,
        "--json-out",
        extended,
        "--add-trace",
    )

    run_script(
        "merge_annotations_into_pkl.py",
        "--pickle_in",
        cds_pkl,
        "--annotations",
        extended,
        "--pickle_out",
        tmp_path / "annotated_pkl",
    )

    annotated = read_pickle(tmp_path / "annotated_pkl" / "batch_0.cds-annotated.pkl")
    products = {
        sid: {f["locus"]: (f.get("gene"), f["product"]) for f in data["features"]} for sid, data in annotated.items()
    }

    assert products == {
        "g1": {"g1_1": ("dnaA", "chromosomal replication initiator"), "g1_2": ("recA", "recombinase A")},
        # identical protein in another genome and a propagated cluster member
        "g2": {"g2_1": ("dnaA", "chromosomal replication initiator"), "g2_2": ("recA", "recombinase A")},
        # nothing to propagate: stays a hypothetical protein
        "g3": {"g3_1": (None, "hypothetical protein")},
    }
    # locus tags and sequences are never overwritten by the representative's
    assert annotated["g2"]["features"][1]["aa"] == PROT_C
    assert annotated["g2"]["features"][1]["aa_hexdigest"] == md5(PROT_C)
