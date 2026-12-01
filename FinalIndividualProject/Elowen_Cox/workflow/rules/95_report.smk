# =============================================================================
# rules/95_report.smk -- the two module-owned figures
#
# REPLICATION REPO: the integrative evidence map (rule figures) and the
# methods/results report (rule report) summarise the whole project, including
# modules that are not in this repository, so they are not included here.
# =============================================================================
# Figures carry a provenance sidecar naming the rule, the inputs and the
# software versions that produced them, and their captions must distinguish
# REPRODUCED results from NEW analyses from HYPOTHESES.
# =============================================================================

rule crosswalk_figure:
    """
    The identifier-offset figure.

    This existed as a standalone script for days and was never a rule, which
    meant the workflow could not produce the figure the methodological result
    is built on. The selftest surfaced that by being the only thing exercising
    it.

    Inputs are committed verification artefacts rather than pipeline outputs:
    the offset profile and the cluster mapping are small, checked-in evidence
    files, so the figure is reproducible from a clean clone without re-running
    the whole pipeline.
    """
    input:
        profile=REPO / "config" / "verification" / "chr1_offset_profile.tsv",
        cluster=REPO / "config" / "verification" / "fbox_cluster_mapping.tsv",
    output:
        png=RESULTS / "28_crosswalk_figure" / "fig_identifier_crosswalk.png",
        pdf=RESULTS / "28_crosswalk_figure" / "fig_identifier_crosswalk.pdf",
    log:
        LOGS / "28_crosswalk_figure.log",
    envmodules:
        MODULES["matplotlib"],
    resources:
        cpus_per_task=1, mem_mb=4000, runtime=15,
    shell:
        r"""
        mkdir -p "$(dirname {log})" "$(dirname {output.png})"
        ( {MLOAD_MPL}python3 {REPO}/scripts/28_crosswalk_figure.py             --profile {input.profile} --cluster {input.cluster}             --outdir "$(dirname {output.png})" ) > {log} 2>&1
        """


# -----------------------------------------------------------------------------
# 65 · F-box cluster architecture figure
#
# Placed beside module 28 because it is a figure module with the same shape:
# matplotlib, pinned module, small inputs, vector + raster out.
#
# DEVIATION FROM THE SCAFFOLD, recorded in docs/05_assumptions_register.md:
# the scaffold named this 65_synteny_cluster.R. It is implemented in Python
# against the matplotlib module already pinned and verified for module 28, and
# it plots domain architecture along the cluster rather than cross-genome
# synteny -- synteny needs the orthology of module 50, and is not what the
# 2020 paper's F-box claim rests on.
#
# The architecture table comes from 45b. If module 45 was skipped for want of
# a Pfam database, that table carries a "# SKIPPED" marker and this rule still
# produces its declared outputs: a figure that states why it is empty.
# -----------------------------------------------------------------------------

rule fbox_cluster_figure:
    input:
        architecture=RESULTS / "45_domains" / "cluster_architecture.tsv",
        cluster=REPO / "config" / "verification" / "fbox_cluster_mapping.tsv",
    output:
        png=RESULTS / "65_cluster_figure" / "fig_fbox_cluster_architecture.png",
        pdf=RESULTS / "65_cluster_figure" / "fig_fbox_cluster_architecture.pdf",
        report=RESULTS / "65_cluster_figure" / "65_cluster_figure_report.txt",
    log:
        LOGS / "65_fbox_cluster_figure.log",
    envmodules:
        MODULES["matplotlib"],
    resources:
        cpus_per_task=1, mem_mb=4000, runtime=15,
    shell:
        r"""
        mkdir -p "$(dirname {log})" "$(dirname {output.png})"
        ( {MLOAD_MPL}python3 {REPO}/scripts/65_fbox_cluster_figure.py \
            --architecture {input.architecture} \
            --cluster {input.cluster} \
            --outdir "$(dirname {output.png})" ) > {log} 2>&1
        """
