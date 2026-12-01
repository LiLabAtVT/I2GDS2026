> **Scope note.** This document was written for the full *Neochlamydia*–*Legionella* project. This repository holds only the replication arm (modules 10–45 and 65), so some entries below refer to modules that are not present here. Nothing has been edited out: an entry you cannot find in the code is in the full project, not missing from this one.

# Human review checklist

A PhD-level reviewer should be able to work through this document and arrive at
a defensible Pass / Conditional / Fail for every stage, using only the evidence
the pipeline emits.

**Outcomes**

- **Pass** — the expected evidence exists and meets the criterion.
- **Conditional** — proceed, but the limitation must appear in the results and
  the limitations section. Conditional is a real outcome, not a soft fail; much
  of this project is legitimately conditional.
- **Fail** — stop. Do not run downstream stages. A Fail that is overridden must
  be recorded in `docs/06_limitations_data_gaps.md` with a named person and a
  reason.

**Rule.** A stage that produces no evidence is a Fail, not a Pass. Silence is
not a result.

---

## Gate 1 · Accession and sample identity

**Evidence:** `results/10_fetch_report.txt`, `resources/10_fetch_manifest.tsv`,
`config/manifest_accessions.tsv`

| # | Criterion | Pass | Conditional | Fail |
|---|---|---|---|---|
| 1.1 | Every accession used appears in the manifest | All rows traced | — | Any undocumented accession |
| 1.2 | `AP017977.1` = 2,586,667 bp and `AP017978.1` = 231,307 bp | Both exact | — | Any mismatch (truncated download) |
| 1.3 | SHA-256 recorded for every downloaded file | All present | — | Any missing |
| 1.4 | Draft assemblies are marked `draft` | R18, EPS4, TUME1, BASK all marked | — | A draft labelled complete |
| 1.5 | `GCA_000648235.2` confirmed as the complete S13 assembly | Verified: ASM64823v2, complete genome, AP017977.1 + AP017978.1, 2,817,974 bp | — | Record describes a different assembly |
| 1.6 | `AP017978` dual naming recorded | Both "plasmid pS13" and "chromosome 2" present | — | Only one name used |

**Reviewer note.** 1.5 is the check that catches the most common error here:
`GCA_000648235.**1**` is the superseded draft. The version suffix is load-bearing.

---

## Gate 2 · Host-proxy labelling and phenotype evidence

**Evidence:** manifest; any output file carrying `host_proxy`;
`docs/05_assumptions_register.md` A-02, A-05, A-06

| # | Criterion | Pass | Conditional | Fail |
|---|---|---|---|---|
| 2.1 | Neff is never described as the S13 host | All references say "proxy" | — | Any text calls it the host genome |
| 2.2 | Outputs depending on Neff carry `host_proxy=true` | Flag present throughout | Flag in the manifest only | Flag absent |
| 2.3 | Neff is NOT flagged as a proxy for the König system | Correctly distinguished | — | Blanket proxy labelling |
| 2.4 | Each phenotype label cites the assay, not the conclusion | Assay + timepoint per row | Assay without timepoint | Label with no assay |
| 2.5 | `unknown` is used for genomes with no published outcome | EPS4, TUME1, background panel all `unknown` | — | Any coded as negative |
| 2.6 | R18 is `no-demonstrated-protection`, not "non-protective" | Correct wording | — | Treated as a clean negative |
| 2.7 | Direct antagonists are in a separate file and never pooled | Separate; no joins | — | Pooled anywhere |
| 2.8 | Host/strain/temperature/MOI differences between the two phenotype papers are stated | Present in results | Present in limitations only | Absent |

**Reviewer note.** 2.8 is the one most likely to be skipped. The entry vs
post-entry contrast is between two experiments that differ in host, pathogen
strain, temperature, MOI and readout. That does not invalidate the contrast, but
it must be visible wherever the contrast is drawn.

---

## Gate 3 · Assembly, annotation and gene-ID integrity

**Evidence:** `results/20_extraction_report.{txt,json}`,
`results/25_crosswalk_report.{txt,json}`, `config/crosswalk_s13_ids.tsv`

| # | Criterion | Pass | Conditional | Fail |
|---|---|---|---|---|
| 3.1 | PDF extraction reconciles CDS counts | 2003 + 172 = 2175, exit 0 | — | Any CDS mismatch |
| 3.2 | 2,175 unique `gene_ID`s, none missing, none repeated | Exact | — | Otherwise |
| 3.3 | Duplicate records in the PDF render are reported, not hidden | Count present (expected 202) | — | Silently deduplicated |
| 3.4 | Non-CDS shortfalls are declared | chr1 rRNA 4/6, chr2 tRNA 0/6 flagged with reasons | — | Reported as clean |
| 3.5 | Crosswalk maps every CDS on both replicons | 0 unmatched either side | — | Any unmatched |
| 3.6 | Offset derived from coordinates, not assumed | Code contains no hard-coded `-1` | — | Arithmetic offset hard-coded |
| 3.7 | Offset pattern matches the record | chr1 −1 uniform; chr2 0 uniform | — | Non-uniform, or contradicts |
| 3.8 | Origin-spanning CDS handled on both replicons | chr1: 1 group / 2 fragments; chr2: 1 group / 1 fragment | — | Unhandled |
| 3.9 | Paper-quoted IDs translated and published | `crosswalk_paper_ids.tsv` present | — | Absent |
| 3.10 | No downstream file uses a MiGAP ID without its INSDC partner | Verified by grep | Documented exception | Bare MiGAP IDs in results |

**Reviewer note.** Check 3.10 by hand at least once. Search the results tree for
`NCS13_1_0051` and confirm every occurrence is accompanied by `NCS13_1_0050`.
This is the single highest-value manual check in the project: the failure it
guards against produces plausible, well-annotated, wrong genes.

---

## Gate 4 · Completeness and contamination given missing raw reads

**Evidence:** `results/30_assembly_qc/`

| # | Criterion | Pass | Conditional | Fail |
|---|---|---|---|---|
| 4.1 | No claim of independent assembly validation | Absent everywhere | — | Any such claim |
| 4.2 | Bimodal structure attributed to the original authors | Cited as their finding | — | Presented as reproduced |
| 4.3 | CheckM2 values reported as a new measurement | Clearly separated from published CheckM | Only CheckM2 run, difference stated | CheckM2 presented as reproducing 93.5/2.0 |
| 4.4 | Published CheckM values quoted as published | 93.5/2.0 complete; 93.5/18.6 draft | — | Altered or merged |
| 4.5 | Draft-vs-complete redundancy reproduced | Dot plot shows the grid pattern | Qualitative only | Not attempted |
| 4.6 | Marker-based completeness limits stated | Explicit | — | Treated as proof of completeness |

**Reviewer note.** 4.3 is a real trap. If CheckM2 returns something near 93.5%,
it will be tempting to call it a reproduction. It is not: different tool,
different model, different marker logic. Agreement would be reassuring;
it would not be replication.

---

## Gate 5 · Orthology, domains, alignments, HGT and phylogeny

**Evidence:** `results/45_domains/`, `results/50_orthology/`,
`results/55_hgt/`, `results/60_phylo/`

| # | Criterion | Pass | Conditional | Fail |
|---|---|---|---|---|
| 5.1 | Annotation harmonised while original IDs preserved | Both present; crosswalk covers all | — | Original IDs lost |
| 5.2 | Draft genomes flagged in every presence/absence output | `absent_or_unassembled` used | — | Bare "absent" for a draft |
| 5.3 | Contig-boundary proximity reported for absence calls | Distance reported | — | Not assessed |
| 5.4 | Domain calls cite model and threshold | Pfam accession + E-value + version | — | Unversioned |
| 5.5 | The F-box cluster's LRR/WD absence is tested, not assumed | Negative result with thresholds | Single tool only | Asserted from the paper |
| 5.6 | No HGT claim on best-hit evidence alone | Phylogeny + topology test + composition for each | Phylogeny only, stated | Best-hit only |
| 5.7 | Alternative explanations for each HGT candidate stated | Gene loss, rate variation, database bias, contamination | Partial | Absent |
| 5.8 | Donor instability across studies addressed | *Micromonas* vs *Acanthamoeba* discussed | Noted in limitations | Not mentioned |
| 5.9 | Trees carry support values and a stated model | Both present | — | Either missing |
| 5.10 | Taxon sampling adequate for the HGT question | Eukaryotic + bacterial outgroups | Narrow, stated | Chlamydiales only |
| 5.11 | Table 3 pattern reproduced with method stated | Counts at both thresholds | Partial | Not attempted |
| 5.12 | Candidates described as candidates | No causal language | — | Function asserted |

**Reviewer note.** 5.6 and 5.8 together are where this project either earns its
HGT discussion or does not. The 2020 paper's HGT call rests on six BLASTP best
hits. Reproducing the best hits reproduces the *observation*; it does not test
the *claim*.

---

## Gate 6 · RNA-seq

**Evidence:** `results/80_rnaseq/`, `results/85_de/`

| # | Criterion | Pass | Conditional | Fail |
|---|---|---|---|---|
| 6.1 | Raw data and full metadata retrieved | Both | Data without complete metadata | Neither |
| 6.2 | Competitive mapping to all three references | Concatenated reference used | — | Sequential single-reference |
| 6.3 | Ambiguous assignments quantified per feature | `ambiguity_rate` reported | Global rate only | Not reported |
| 6.4 | High-ambiguity features flagged | Pre-registered threshold | Post-hoc threshold, stated | Unflagged |
| 6.5 | Published analysis reproduced as published | Replicate exclusion applied as described | Approximate, differences stated | Not attempted |
| 6.6 | Replicate-exclusion sensitivity analysis run | All three variants reported | Two variants | Only the published one |
| 6.7 | Exclusion-dependent genes labelled | `exclusion_dependent` flag | — | Unlabelled |
| 6.8 | Contrasts stated explicitly | Design matrix in output | — | Implicit |
| 6.9 | Multiple-testing correction named with threshold | Method + alpha | — | Uncorrected p-values |
| 6.10 | Biological vs technical replication distinguished | Stated | — | Conflated |

**Reviewer note.** 6.6 is non-negotiable per the project requirements. If the
published DE set and the all-replicates DE set differ substantially, that is a
finding and belongs in the results, not a problem to be tuned away.

---

## Gate 7 · 16S amplicon and ecological interpretation

**Evidence:** `results/90_amplicon/` — CONDITIONAL module

| # | Criterion | Pass | Conditional | Fail |
|---|---|---|---|---|
| 7.1 | Module refuses to run without the design table | Hard stop with a clear message | — | Runs on assumed covariates |
| 7.2 | Covariates modelled: source water, pipe material, copper, time/event | All four | Subset, stated | Ignored |
| 7.3 | Biological replication structure respected | Nested/blocked design | Stated | Pseudoreplication |
| 7.4 | Compositionality handled | CLR or equivalent | Stated alternative | Raw proportions tested |
| 7.5 | No intracellular-pairing inference from co-occurrence | Explicitly disclaimed | — | Mechanism inferred |
| 7.6 | 16S resolution limits stated | Genus-level caveat | — | Species-level claims |
| 7.7 | Primer/region and pipeline versions recorded | All present | — | Missing |

**Reviewer note.** 7.5 is the central interpretive risk. *Neochlamydia* and
*Legionella* co-varying in a premise-plumbing system is consistent with
symbiont-mediated protection and with half a dozen other explanations, including
both simply tracking amoeba abundance.

---

## Gate 8 · Figures, reproducibility, scripts, limitations

**Evidence:** `results/95_figures/`, every script header, `logs/`

| # | Criterion | Pass | Conditional | Fail |
|---|---|---|---|---|
| 8.1 | Every figure traceable to the rule and inputs that made it | Provenance sidecar per figure | Figure-level only | Untraceable |
| 8.2 | Every script has the full header block | Purpose, rationale, I/O, parameters, versions, citations, resources, runtime, failure behaviour | One or two fields missing | No header |
| 8.3 | No hard-coded personal paths | Clean grep for `/home/`, `/Users/`, usernames | — | Any found |
| 8.4 | Software versions recorded per run | Captured from the module stack | — | Not recorded |
| 8.5 | Slurm job IDs, resource requests and `sacct` usage recorded | All jobs | Partial | None |
| 8.6 | Workflow re-runs from a clean checkout | Dry-run clean; full run reproduces | Dry-run only | Neither |
| 8.7 | README lets another lab run it | Another team's rerun succeeds | Succeeds with help | Fails |
| 8.7a | Setup works from a FRESH CLONE, not just from the author's working copy | Clone, add config + restricted PDFs, render, run gates — no manual mkdir | Works after one documented fix-up | Fails |
| 8.8 | Limitations section covers every Conditional outcome | One-to-one coverage | Most | Missing |
| 8.9 | Conditional modules documented as conditional in the results | Explicit | — | Silently omitted |
| 8.9a | A skipped module's output file is SELF-DESCRIBING, never silently empty | File carries a `# SKIPPED` marker and consumers refuse it | Marker present, consumers do not check | Empty file indistinguishable from a null result |
| 8.10 | Figures distinguish reproduced / new / hypothesis | Labelled in captions | In text only | Not distinguished |

**Reviewer note.** 8.7 is tested for real on **3 December**, when another team
reruns this code. Treat that as the acceptance test it is.

8.9a exists because module 45 skipped cleanly without Pfam, exited 0, and
produced no output file at all -- which Snakemake correctly treated as a failed
rule. The fix is not to drop the output declaration: it is to write a file that
says, in its own first line, that no analysis was performed. An empty results
file and a genuine null result must never look the same.

8.7a exists because this failed once already: `workflow/profiles/arc/` held only
a gitignored file, and git does not track empty directories, so the directory
simply did not exist in a clone and the profile renderer had nowhere to write.
An author's working copy never shows this — only a clone does. Test on a clone.

---

## Gate 9 · Assumptions and their impact

**Evidence:** `docs/05_assumptions_register.md`

| # | Criterion | Pass | Conditional | Fail |
|---|---|---|---|---|
| 9.1 | Every assumption listed with: why, what it affects, impact, confidence, how to check, what changes if wrong | All six fields, all entries | Some entries partial | Fields missing throughout |
| 9.2 | Assumptions distinguished from facts, hypotheses, implementation choices | Four categories used consistently | — | Conflated |
| 9.3 | Sensitivity analysis run for every material assumption | Run, or an explicit statement of why it cannot be | Some unexplained | Neither |
| 9.4 | Assumption impacts reflected in results and limitations | Traceable both ways | One direction | Neither |
| 9.5 | No material assumption is hidden | Reviewer finds none unlisted | — | Unlisted assumption found |
| 9.6 | Published-method discrepancies flagged, not resolved | All seven (D-01…D-07) present | Some resolved silently | Hidden |

**How to audit 9.5.** Pick three results at random, trace each back to its
inputs, and ask what had to be true for the result to mean what it says. Every
such "had to be true" should already be in the register.

---

## Sign-off

| Gate | Outcome | Reviewer | Date | Notes |
|---|---|---|---|---|
| 1 Accession identity | | | | |
| 2 Host proxy / phenotype | | | | |
| 3 Annotation / gene ID | | | | |
| 4 Completeness | | | | |
| 5 Comparative genomics | | | | |
| 6 RNA-seq | | | | |
| 7 Amplicon | | | | |
| 8 Figures / reproducibility | | | | |
| 8.10 Module 70 contig anchor | | | | >=28/30 contig values match a deposited contig length |
| 8.11 Module 70 chance control | | | | decoy ORF rate reported; `remapped` rests on a hit |
| 8.12 Profile freshness | | | | render runs every time; `PROFILE UPDATED` seen when template moves |
| 8.13 Hard deps fail, not skip | | | | missing phmmer exits 2; only optional DBs may skip |
| 8.14 Output contract | | | | declared == written, both directions, skip path included |
| 8.15 Compute-node modules | | | | `06_check_compute_node_modules.sh` all OK |
| 9 Assumptions | | | | |
