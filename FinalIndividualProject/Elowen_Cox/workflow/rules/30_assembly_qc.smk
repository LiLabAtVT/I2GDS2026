# =============================================================================
# rules/30_assembly_qc.smk -- completeness, contamination, draft-vs-complete
# =============================================================================
# Reproduces what CAN be reproduced from Table 2 and Fig. 2 of the 2020 paper.
# What cannot: anything requiring the raw PacBio/MinION reads. Those are not
# public, so the bimodal genomic structure is reported as the original authors'
# finding and is NOT independently validated here.
#
# NOTE ON CheckM: the paper used CheckM v1 with the Chlamydiae taxon_set.
# CheckM2 is a different tool with a different model and its numbers are NOT a
# reproduction of CheckM's. See docs/05_assumptions_register.md A-07.
# =============================================================================

rule assembly_qc:
    input:
        complete_chr=RESOURCES / "genomes" / "AP017977.1.fasta",
        complete_pls=RESOURCES / "genomes" / "AP017978.1.fasta",
        draft=RESOURCES / "genomes" / "BASK01_wgs.fasta",
    output:
        summary=RESULTS / "30_assembly_qc" / "assembly_qc_summary.tsv",
    log:
        LOGS / "30_assembly_qc.log",
    conda:
        "../envs/checkm2.yaml"
    params:
        # Empty unless set in config/arc.yaml. The script treats an unset
        # CHECKM2DB as "skip CheckM2, keep every other statistic" rather than
        # as an error, because a 3 GB database is a reasonable thing not to
        # have on a first run.
        checkm2db=config.get("databases", {}).get("checkm2_db", "") or "",
    resources:
        cpus_per_task=n_cpus("assembly_qc", 16),
        mem_mb=mem_in_mb("assembly_qc", 64),
        runtime=minutes("assembly_qc", "06:00:00"),
    shell:
        r"""
        mkdir -p "$(dirname {log})" "$(dirname {output.summary})"
        if [ -n "{params.checkm2db}" ]; then export CHECKM2DB="{params.checkm2db}"; fi
        bash {REPO}/scripts/30_assembly_qc.sh \
            --complete {input.complete_chr} --complete {input.complete_pls} \
            --draft {input.draft} \
            --outdir "$(dirname {output.summary})" > {log} 2>&1
        """

rule dotplot_draft_vs_complete:
    """
    Align the 2014 draft to the closed assembly and show the correspondence.

    Not assembly validation: the raw long reads were never deposited (A-04).
    Disagreement between the two assemblies is reported, never adjudicated.
    """
    input:
        draft=RESOURCES / "genomes" / "BASK01_wgs.fasta",
        chr1=RESOURCES / "genomes" / "AP017977.1.fasta",
        chr2=RESOURCES / "genomes" / "AP017978.1.fasta",
    output:
        paf=RESULTS / "35_dotplot" / "draft_vs_complete.paf",
        summary=RESULTS / "35_dotplot" / "alignment_summary.tsv",
        report=RESULTS / "35_dotplot" / "35_dotplot_report.txt",
        # The Fig. 2 dot plot. The script always wrote it but the rule never
        # declared it, so Snakemake did not track it and a missing figure
        # would not have been noticed.
        fig_png=RESULTS / "35_dotplot" / "fig_dotplot.png",
        fig_pdf=RESULTS / "35_dotplot" / "fig_dotplot.pdf",
    log:
        LOGS / "35_dotplot.log",
    envmodules:
        MODULES["minimap2"], MODULES["matplotlib"],
    resources:
        cpus_per_task=4, mem_mb=16000, runtime=60,
    shell:
        r"""
        mkdir -p "$(dirname {log})" "$(dirname {output.paf})"
        ( {MLOAD_DOTPLOT}bash {REPO}/scripts/35_dotplot_draft_vs_complete.sh \
            --draft {input.draft} \
            --complete {input.chr1} --complete {input.chr2} \
            --outdir "$(dirname {output.paf})" ) > {log} 2>&1
        """


