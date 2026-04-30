from pathlib import Path

HMM_PROFILE_MODE = str(
    config.get("scoring", {}).get("hmm_profile_mode", "provided")
).strip().lower()
SCORING_REFERENCE_SOURCE = str(
    config.get("scoring", {}).get("reference_source", "dataset")
).strip().lower()
HMM_BUILT_PROFILE = f"{OUTPUT_DIR}/scoring/reference_profile.hmm"
SCORING_GENOME_IDS_TXT = f"{OUTPUT_DIR}/scoring/genome_ids.txt"


checkpoint list_scoring_genomes:
    input:
        manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
        contigs_tsv=f"{OUTPUT_DIR}/genomes/contigs.tsv",
    output:
        genome_ids_txt=SCORING_GENOME_IDS_TXT,
    log:
        "logs/scoring/list_scoring_genomes.log",
    conda:
        "../envs/core.yaml",
    script:
        "../scripts/scoring/list_scoring_genomes.py"


def _scoring_genome_ids(_wildcards):
    checkpoint_output = checkpoints.list_scoring_genomes.get().output.genome_ids_txt
    genome_ids = [
        line.strip()
        for line in Path(str(checkpoint_output)).read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]
    if not genome_ids:
        raise ValueError("Scoring genome list is empty")
    return genome_ids


def _hmm_shards(wildcards):
    return expand(
        f"{OUTPUT_DIR}/scoring/shards/hmm/{{genome_id}}.tsv",
        genome_id=_scoring_genome_ids(wildcards),
    )


def _rules_shards(wildcards):
    return expand(
        f"{OUTPUT_DIR}/scoring/shards/rules/{{genome_id}}.tsv",
        genome_id=_scoring_genome_ids(wildcards),
    )


def _esm_shards(wildcards):
    return expand(
        f"{OUTPUT_DIR}/scoring/shards/esm/{{genome_id}}.tsv",
        genome_id=_scoring_genome_ids(wildcards),
    )


def _blast_shards(wildcards):
    return expand(
        f"{OUTPUT_DIR}/scoring/shards/blast/{{genome_id}}.tsv",
        genome_id=_scoring_genome_ids(wildcards),
    )


rule build_hmm_profile:
    input:
        manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
        dataset_tsv=lambda wc: f"{OUTPUT_DIR}/candidates/precursor_dataset.tsv"
        if HMM_PROFILE_MODE == "build_from_dataset"
        else [],
        source_faa=lambda wc: config.get("scoring", {}).get("hmm_build_faa")
        if HMM_PROFILE_MODE == "build_from_fasta"
        else [],
    output:
        hmm=HMM_BUILT_PROFILE,
    params:
        mode=HMM_PROFILE_MODE,
        hmmbuild_bin=config.get("scoring", {}).get("hmmbuild_bin", "hmmbuild"),
        mafft_bin=config.get("scoring", {}).get("mafft_bin", "mafft"),
    log:
        "logs/scoring/build_hmm_profile.log",
    conda:
        "../envs/core.yaml",
    script:
        "../scripts/scoring/build_hmm.py"


rule score_hmm_genome:
    input:
        manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
        orfs_tsv=f"{OUTPUT_DIR}/orfs/shards/{{genome_id}}.tsv",
        hmm_profile=lambda wc: HMM_BUILT_PROFILE
        if HMM_PROFILE_MODE in {"build_from_dataset", "build_from_fasta"}
        else config.get("scoring", {}).get("hmm_profile", f"{INPUT_DIR}/classifier.hmm"),
    output:
        tsv=f"{OUTPUT_DIR}/scoring/shards/hmm/{{genome_id}}.tsv",
    params:
        evalue_cutoff=config.get("scoring", {}).get("hmm_evalue_cutoff", 0.01),
        hmmsearch_bin=config.get("scoring", {}).get("hmmsearch_bin", "hmmsearch"),
    log:
        "logs/scoring/hmm/{genome_id}.log",
    conda:
        "../envs/core.yaml",
    script:
        "../scripts/scoring/score_hmm.py"


rule merge_hmm_orf_scores:
    input:
        shards=_hmm_shards,
    output:
        tsv=f"{OUTPUT_DIR}/scoring/hmm_orf_scores.tsv",
    params:
        table_name="hmm_orf_scores",
    log:
        "logs/scoring/merge_hmm_orf_scores.log",
    conda:
        "../envs/core.yaml",
    script:
        "../scripts/scoring/merge_score_shards.py"


rule score_rules_genome:
    input:
        manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
        orfs_tsv=f"{OUTPUT_DIR}/orfs/shards/{{genome_id}}.tsv",
        rules_json=lambda wc: config.get("scoring", {}).get("rules_json"),
    output:
        tsv=f"{OUTPUT_DIR}/scoring/shards/rules/{{genome_id}}.tsv",
    params:
        top_n_predictions=config.get("scoring", {}).get("rules_top_n_predictions", 3),
        allow_inverted=config.get("scoring", {}).get("rules_allow_inverted", False),
        min_leader_aa=config.get("scoring", {}).get("rules_min_leader_aa", 10),
    log:
        "logs/scoring/rules/{genome_id}.log",
    conda:
        "../envs/core.yaml",
    script:
        "../scripts/scoring/score_rules.py"


rule merge_rules_orf_scores:
    input:
        shards=_rules_shards,
    output:
        tsv=f"{OUTPUT_DIR}/scoring/rules_orf_scores.tsv",
    params:
        table_name="rules_orf_scores",
    log:
        "logs/scoring/merge_rules_orf_scores.log",
    conda:
        "../envs/core.yaml",
    script:
        "../scripts/scoring/merge_score_shards.py"


rule score_esm_genome:
    input:
        manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
        orfs_tsv=f"{OUTPUT_DIR}/orfs/shards/{{genome_id}}.tsv",
        dataset_tsv=lambda wc: f"{OUTPUT_DIR}/candidates/precursor_dataset.tsv"
        if SCORING_REFERENCE_SOURCE == "dataset"
        else [],
        reference_pt=lambda wc: f"{OUTPUT_DIR}/embeddings/candidate_embeddings.pt"
        if SCORING_REFERENCE_SOURCE == "dataset"
        else config.get("scoring", {}).get("esm_reference_pt"),
        reference_ids=lambda wc: f"{OUTPUT_DIR}/embeddings/candidate_ids.txt"
        if SCORING_REFERENCE_SOURCE == "dataset"
        else config.get("scoring", {}).get("esm_reference_ids"),
    output:
        tsv=f"{OUTPUT_DIR}/scoring/shards/esm/{{genome_id}}.tsv",
    params:
        reference_source=SCORING_REFERENCE_SOURCE,
        top_n=config.get("scoring", {}).get("esm_top_n", 5),
        model=config.get("embeddings", {}).get("model", "facebook/esm2_t6_8M_UR50D"),
        layer=config.get("embeddings", {}).get("layer", -1),
        max_residues=config.get("embeddings", {}).get("max_residues", 1022),
        chunk_overhang=config.get("embeddings", {}).get("chunk_overhang", 0),
        device=config.get("embeddings", {}).get("device", "cpu"),
        score_batch_size=config.get("scoring", {}).get("esm_score_batch_size", 2048),
    log:
        "logs/scoring/esm/{genome_id}.log",
    conda:
        "../envs/embeddings.yaml",
    script:
        "../scripts/scoring/score_esm.py"


rule merge_esm_orf_scores:
    input:
        shards=_esm_shards,
    output:
        tsv=f"{OUTPUT_DIR}/scoring/esm_orf_scores.tsv",
    params:
        table_name="esm_orf_scores",
    log:
        "logs/scoring/merge_esm_orf_scores.log",
    conda:
        "../envs/core.yaml",
    script:
        "../scripts/scoring/merge_score_shards.py"


rule score_blast_genome:
    input:
        manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
        orfs_tsv=f"{OUTPUT_DIR}/orfs/shards/{{genome_id}}.tsv",
        dataset_tsv=lambda wc: f"{OUTPUT_DIR}/candidates/precursor_dataset.tsv"
        if SCORING_REFERENCE_SOURCE == "dataset"
        else [],
        reference_faa=lambda wc: []
        if SCORING_REFERENCE_SOURCE == "dataset"
        else config.get("scoring", {}).get("reference_faa"),
    output:
        tsv=f"{OUTPUT_DIR}/scoring/shards/blast/{{genome_id}}.tsv",
    params:
        reference_source=SCORING_REFERENCE_SOURCE,
        blast_top_n=config.get("scoring", {}).get("blast_top_n", 5),
        blastp_bin=config.get("scoring", {}).get("blastp_bin", "blastp"),
        blast_max_target_seqs=config.get("scoring", {}).get("blast_max_target_seqs", 0),
    log:
        "logs/scoring/blast/{genome_id}.log",
    conda:
        "../envs/core.yaml",
    script:
        "../scripts/scoring/score_blast.py"


rule merge_blast_orf_scores:
    input:
        shards=_blast_shards,
    output:
        tsv=f"{OUTPUT_DIR}/scoring/blast_orf_scores.tsv",
    params:
        table_name="blast_orf_scores",
    log:
        "logs/scoring/merge_blast_orf_scores.log",
    conda:
        "../envs/core.yaml",
    script:
        "../scripts/scoring/merge_score_shards.py"
