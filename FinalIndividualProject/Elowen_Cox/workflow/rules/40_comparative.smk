# =============================================================================
# rules/40_comparative.smk -- harmonised annotation and domain scan
#
# REPLICATION REPO: orthology, the HGT screen, phylogenetics and the LRR
# inventory are NOT here. They extend past Yamagishi et al. 2020, so a
# reviewer has no published result to check them against. They live in the
# full project repository.
# =============================================================================
# Every gene identifier entering these rules must have come through the
# crosswalk (rule build_id_crosswalk). The crosswalk is listed as an explicit
# input to each rule so that the dependency is enforced by the DAG rather than
# by convention.
# =============================================================================

PANEL = RESOURCES / "genomes"

rule harmonize_annotation:
    """
    Produce comparable proteomes across the panel WITHOUT discarding original
    identifiers. Re-predicting genes uniformly removes an annotation-pipeline
    confound; keeping the original IDs preserves traceability to the
    literature. Both are required; neither alone is sufficient.
    """
    input:
        crosswalk=RESULTS / "25_crosswalk" / "crosswalk_s13_ids.tsv",
        embl_dir=RESOURCES / "annotations",
    output:
        faa=RESULTS / "40_harmonized" / "panel_proteins.faa",
        map=RESULTS / "40_harmonized" / "id_map.tsv",
    log:
        LOGS / "40_harmonize.log",
    resources:
        # Measured, not guessed: 40 is stdlib-only Python over three EMBL
        # records and completes in seconds. The scaffold's 8 CPU / 16 GB was a
        # placeholder, like module 70's was, and would idle an allocation.
        cpus_per_task=1, mem_mb=4000, runtime=20,
    shell:
        r"""
        mkdir -p "$(dirname {log})" "$(dirname {output.faa})"
        python3 {REPO}/scripts/40_extract_proteomes.py \
            --embl-dir {input.embl_dir} --crosswalk {input.crosswalk} \
            --outdir "$(dirname {output.faa})" > {log} 2>&1
        """

rule domain_scan:
    """
    Pfam/HMMER scan. The claim being tested is specific and negative: that the
    14 tandem F-box genes retain the F-box domain (PF00646) while LACKING the
    LRR and WD40 domains that canonical F-box proteins use to bind substrates.
    A negative domain call needs a stated threshold to mean anything, so both
    the model version and the E-value cutoff are recorded per call.
    """
    input:
        faa=RESULTS / "40_harmonized" / "panel_proteins.faa",
        crosswalk=RESULTS / "25_crosswalk" / "crosswalk_s13_ids.tsv",
        cluster=REPO / "config" / "verification" / "fbox_cluster_mapping.tsv",
    output:
        calls=RESULTS / "45_domains" / "domain_calls.tsv",
        # 45b writes this too, and the script's own header has always listed
        # it, but the rule never declared it. An undeclared output is invisible
        # to Snakemake, so module 65 could not depend on it: the DAG failed
        # with MissingInputException for a file the pipeline does produce.
        architecture=RESULTS / "45_domains" / "cluster_architecture.tsv",
    log:
        LOGS / "45_domain_scan.log",
    envmodules:
        MODULES["hmmer"],
    params:
        # Empty unless databases.pfam_a is set in config/arc.yaml. Without it
        # the module reports SKIPPED and still writes the cluster inventory.
        pfam_arg=lambda w: (
            f"--pfam {config['databases']['pfam_a']}"
            if config.get("databases", {}).get("pfam_a", "")
            and not str(config["databases"]["pfam_a"]).startswith("REQUIRED_USER_SETTING")
            else ""
        ),
    resources:
        cpus_per_task=n_cpus("domain_scan", 16),
        mem_mb=mem_in_mb("domain_scan", 32),
        runtime=minutes("domain_scan", "08:00:00"),
    shell:
        r"""
        mkdir -p "$(dirname {log})" "$(dirname {output.calls})"
        ( {MLOAD_HMMER}bash {REPO}/scripts/45_domain_scan.sh \
            --proteins {input.faa} --crosswalk {input.crosswalk} \
            --cluster {input.cluster} \
            {params.pfam_arg} \
            --outdir "$(dirname {output.calls})" ) > {log} 2>&1
        """
