# Highlighted passages from the ALS 5224 student plans

Yellow highlighted text from the plans Dr. Li shared. Each section is one plan. Highlights mark the chosen approach or the reusable computational stages.

## Yuwen: Bulk RNA seq, chestnut blight time course (Castanea mollissima, C. dentata, F1)

- Approach 2: Time-course analysis. This approach uses DESeq2 likelihood ratio tests (LRT) and maSigPro to investigate genotype-dependent temporal expression responses. It may reveal differences in response timing, magnitude, and duration, providing additional insights into disease resistance mechanisms. However, the unevenly spaced sampling times and limited replication in some conditions may affect the reliability of temporal patterns.

## Shuang: 16S full length PacBio, crabmeat shelf life

- Approach A – ASV-based: DADA2 (PacBio mode) + SILVA, downstream in R. Remove primers and orient reads, quality-filter, learn PacBio-specific error rates, infer exact amplicon sequence variants (ASVs), remove chimeras, assign taxonomy with the naive Bayesian classifier against SILVA, then analyze in phyloseq/vegan.

## Orlando: 16S Illumina V3V4, soybean rhizosphere community assembly

- A. ASV + compositional + bin-level null model (selected)
- DADA2 ASVs; ANCOM-BC2 paired by plot; split-plot PERMANOVA; iCAMP (phylogenetic bins)
- Exact variants let us follow individual Pseudomonas winners per plot; processes estimated per lineage
- Heavy: ~1,000 null communities per bin per plot pair; needs HPC (about one day per site)
- Process shares per site, compartment and lineage; compositionally corrected enrichment
- Processes are inferred, not measured; V3–V4 limits species names

## Kushal: GWAS and genomic prediction, wheat DON concentration

- Approach 1: Single-locus GWAS using a Mixed Linear Model (MLM) and GBLUP
- This approach will use a mixed linear model to identify SNPs associated with DON concentration while accounting for population structure and genetic relatedness. Genomic prediction will subsequently be performed using Genomic Best Linear Unbiased Prediction (GBLUP). The R package rrBLUP will be used to run both analyses.

## Elowen: Genome level reproduction, Neochlamydia S13 amoeba symbiont

- Stage 02 — Assembly-level reproduction of the 2020 paper
- Validate sequence identifiers, assembly length, number of replicons, topology metadata, and checksums for AP017977 and AP017978.
- Reproduce published genome statistics, annotation summaries, completeness checks, candidate gene searches, comparative genome plots, and reported phylogenetic distributions as closely as the deposited assemblies and available databases permit.
- Reconcile original gene identifiers with the deposited annotation using an explicit crosswalk.
- Report the raw-read-dependent steps that cannot be reproduced: assembly generation, read-coverage-based host/symbiont separation, read-level correction, and long-read validation of alternate structures.
- Document source-paper discrepancies instead of silently resolving them. Examples include reported Pilon iteration counts, PacBio read counts, and differences between reported contig counts and accession ranges.

## Vinny: Metatranscriptomic virome discovery, Botrytis cinerea

- Stage 02 — cleaning (BBTools). Remove adapters, artifacts/PhiX, short reads, and ribosomal sequences (bbduk with an rRNA reference, e.g., SILVA). Record reads before/after per pool. Paper cites BBTools without parameters; use defaults documented in docs/deviations.md.
- Stage 03 — de novo assembly. Trinity per pool (paper used v2.3.2; a newer version is acceptable if recorded). Trinity on ~100 M pairs is memory- and time-heavy: test on one small pool or a subsample (seqtk sample/reformat.sh samplereads) first, then submit one array job per pool with --max_memory and --CPU matched to the Slurm request. Keep only Trinity.fasta and the gene-trans map; delete Trinity’s intermediate directories after checking outputs.
- Stage 04 — viral contig identification. 1. BLASTn against a viral nucleotide database (paper: custom viral DB, NCBI BLAST 2.8; record whichever DB you use, e.g., RefSeq viral). 2. DIAMOND blastx of candidates (and, separately, all contigs for MEGAN-style taxonomic profiling) against NCBI nr; paper used the October 2019 snapshot, so record the date of whatever nr you download. 3. Keep contigs > 1,000 nt, manually inspect borderline ones (identity, alignment length, query length), and separate real viruses from endogenized viral elements/host sequence (mapping to the B. cinerea genome helps). 4. Export a table of per-contig best hits, genome type guess (dsRNA, ssRNA+, ssRNA−, ssDNA), and pool of origin.
- Stage 05 — dereplication and curation. Within each pool, cluster at 90% nt identity over 90% length and keep the longest contig per cluster (mmseqs2 easy-cluster or cd-hit-est, document settings). Then pick sequences with complete coding sequences, predict ORFs (getorf/orfipy; use the right genetic code, mitoviruses use the mitochondrial code), and group variants (> 95% aa identity and identical genome organization). Pair multi-segment viruses by conserved 5′/3′ termini and co-occurrence across pools (the paper’s bisegmented binarnaviruses BcBNV1/2/3/5 and the trisegmented BcBV1 are the key test cases; BcMyV4 is tetrasegmented). Output results/05_curated_viruses.tsv and results/05_curated_viruses.fasta with a virus_id, segment, pool, genome_type column set.
- Stage 06 — abundance and presence/absence. Map cleaned reads of each pool to the curated set (bwa mem; samtools; the paper reports bwa). Count mapped reads per virus per pool; apply the > 500-read presence threshold. Reproduce the Fig 1 and Fig 2 style bubble charts (log10 reads) and the geographic summary (55 shared / 32 Spain / 5 Italy).
- Stage 07 — taxonomy and phylogeny. For each virus family/clade, extract RdRp proteins, add reference sequences from the paper’s trees (GenBank accessions are printed in Figs 4, 5, 7, 9, 11, 12), align (Clustal Omega, MUSCLE or MAFFT), trim, and run IQ-TREE (paper: VT+F+I+G4 / LG+F+I+G4 / WAG+F+I+G5 depending on the tree, 1,000 bootstrap replicates). Standard bootstrap is slow; ultrafast bootstrap (-B 1000) is an acceptable documented deviation. Check that the binarnavirus clade (BcBNV1/2/3/5) is separate from true narnaviruses and Matryoshka RNA virus 1.
