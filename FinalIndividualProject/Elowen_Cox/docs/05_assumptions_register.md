> **Scope note.** This document was written for the full *Neochlamydia*–*Legionella* project. This repository holds only the replication arm (modules 10–45 and 65), so some entries below refer to modules that are not present here. Nothing has been edited out: an entry you cannot find in the code is in the full project, not missing from this one.

# Assumptions register and published-method discrepancies

Every assumption this pipeline makes, why it was made, what it affects, how
wrong it could be, and what would change if it were wrong.

**The distinction this document exists to enforce:**

| Kind | Definition | How it is written |
|---|---|---|
| **Fact** | Stated in a publication or read from a database record | Cited, with the source |
| **Assumption** | Something we decided to treat as true in order to proceed | Listed below with an impact assessment |
| **Hypothesis** | A biological claim the data is consistent with but does not establish | Labelled as such wherever it appears |
| **Implementation choice** | A decision with no biological content (file layout, tool version) | Recorded, not argued |

Confusing the second with the first is the failure mode this project is most
exposed to, because the source material does it repeatedly: a gene annotated
"F-box only protein 11" is a *prediction*, not an observation, and the 2020
paper's own mechanism figure is explicitly hypothetical.

---

## 1. Assumptions about data identity

### A-01 · The deposited assembly is the genome the phenotype papers studied

**Assumption.** `GCA_000648235.2` / `AP017977.1` + `AP017978.1` is the genome of
the same *Neochlamydia* S13 population whose entry-inhibition phenotype Maita
et al. 2018 measured.

**Why made.** Same laboratory, same strain designation, same host amoeba line,
and the 2020 paper cites the 2014 draft of the same organism.

**Affects.** Everything. Every genotype-to-phenotype statement in the project.

**Impact if wrong.** Fatal to the central claim, but in a specific way: the
genomics would describe an organism whose phenotype was never measured.

**Confidence.** High.

**How to check.** Not checkable from public data. The symbiont cannot be
cultured axenically, no isolate-level resequencing of the phenotyped line is
deposited, and the host amoeba has no deposited genome.

**Sensitivity analysis.** Not possible. Recorded as an irreducible assumption.

---

### A-02 · *A. castellanii* Neff stands in for the real S13 host

**Assumption.** `GCA_000313135.1` (Neff) can serve as a host-genome proxy where
the pipeline needs an *Acanthamoeba* reference.

**Why made.** The actual S13 host is an uncharacterised environmental
*Acanthamoeba* sp. (genotype T4) with no deposited assembly. The 2020 authors
made the same substitution and said so: *"the host genome sequence was not
available; thus, we applied A. castellanii str. Neff as the second-best
alternative."*

**Affects.** The host-to-symbiont HGT screen (module 55); any competitive
read assignment that includes a host reference (module 80); the symbiont-per-cell
estimate if reproduced.

**Impact if wrong — and it is partly wrong by construction.** Neff is a
different strain of a genus with substantial intraspecific genome variation.
A horizontally transferred gene whose true donor was the real host may have no
close Neff homolog, producing **false negatives**; and divergence between Neff
and the real host inflates apparent evolutionary distance, weakening every
"best hit to *Acanthamoeba*" inference.

Note that Neff is **not** a proxy in the König system — there it is the genuine
experimental host. The proxy caveat applies only to S13-related analyses.

**Confidence.** Medium that it is adequate; high that it is the only option.

**How to check.** Sequence the actual host. Out of scope.

**Sensitivity analysis.** Module 55 reports, for every HGT candidate, the best
hit to Neff *and* the best hit across all available *Acanthamoeba* and
Amoebozoa sequences separately, so that dependence on Neff specifically is
visible rather than buried.

**Every output depending on this assumption carries `host_proxy=true`.**

---

### A-03 · The paper's gene names refer to the MiGAP namespace

**Assumption.** When Yamagishi et al. 2020 writes `NCS13_1_0051`, it means the
MiGAP annotation in its own supplement, not the `/locus_tag` in the deposited
record.

**Why made.** Three independent lines of evidence, all verified 2026-11-12:

1. Coordinate join. MiGAP `NCS13_1_0002.1` (2078–3073) is INSDC
   `NCS13_1_0001` (2078–3073); the offset holds from gene 2 through at least
   gene 670.
2. Cluster structure. The paper's tandem F-box array "NCS13_1_0045–0058,
   14 genes" matches MiGAP `0045`–`0058` exactly: fourteen genes, all minus
   strand, 68,000–75,783 bp, 213–384 bp each. The same span in INSDC numbering
   (`0045`–`0058`) is *not* a clean array — INSDC `0058` is a 2,181 bp
   plus-strand gene that breaks the pattern.
3. Internal consistency. All five genes the paper names as LRR + F-box
   (`0558`, `0920`, `0921`, `1815`, `1964`) are annotated "Leucine-rich repeat
   (LRR) protein" in the MiGAP namespace.

**Affects.** Every gene-level claim in the project.

**Impact if wrong.** Severe and silent — see §4 D-01.

**Confidence.** High.

**How to check.** Done, and enforced in code: `25_build_id_crosswalk.py` derives
the mapping from coordinates and fails if the pattern it finds contradicts the
recorded expectation.

---

### A-04 · GSE54012 is *not* assumed to correspond to Maita Table S1

**Not an assumption — a refusal to make one.**

The Maita 2018 microarray supplement (Table S1) reports normalized intensities
for ~4,323 Agilent probes (`CUST_*_PI428887760`) against S13WT uninfected,
Lp666 (= Lp01) and Lp667 (= Lp02), on two dates. GEO series GSE54012 appears
related. **The sample sets and designs have not been reconciled.**

**Decision.** Module 75 is CONDITIONAL. It will not merge the two sources. If
linkage cannot be established by matching sample counts, conditions, dates and
probe identifiers, the module is excluded and recorded as a data gap.

**Impact of getting this wrong.** Merging a mismatched expression set into the
legacy probe layer would create a phantom expression signal for the LRR
candidates — precisely the evidence stream the study design leans on for
prioritisation.

---

## 2. Assumptions about phenotype labels

### A-05 · Stage labels are assay-derived, not inferred from outcome

**Assumption.** "Entry inhibition" and "post-entry inhibition" are
distinguishable from the published assays, not merely two descriptions of
"less *Legionella*".

**Why made.** The two papers measured uptake directly and got opposite answers:
Maita found severely reduced uptake with normal intracellular growth once
entry occurred; König explicitly tested uptake, found it unimpaired (including
with excess extracellular symbionts), and located the defect at the transition
to the transmissive phase.

**Affects.** The entire comparative framing.

**Impact if wrong.** The project's organising axis collapses into a single
"protection" variable, and the genomic comparison loses its contrast.

**Confidence.** High for these two systems.

**Caveat carried into the results.** The two phenotypes were measured in
*different host backgrounds* (S13's uncharacterised T4 isolate vs. *A.
castellanii* Neff), with different *Legionella* strains, MOIs, temperatures and
timepoints. Host background demonstrably matters — König showed the degree of
protection varies with amoeba isolate and temperature. **Stage assignment is
therefore a property of a host–symbiont–pathogen *system*, not of a symbiont
genome.** The manifest records host pairing, assay, and timepoint for exactly
this reason.

---

### A-06 · "No demonstrated protection" is not "no protection"

**Assumption.** The R18 system is labelled `no-demonstrated-protection`, not
"non-protective".

**Why made.** Ishida et al. 2014 showed R18-bearing amoebae permit *Legionella*
growth under the conditions tested. Absence of protection under one condition is
not absence of protection.

**Affects.** Any comparative test treating R18 as a negative control.

**Impact if wrong.** A false-negative control weakens or inverts
presence/absence comparisons. Compounded by R18 being a 795-contig **draft**:
gene absence in a draft may be assembly gap rather than biology.

**Confidence.** Medium.

**Mitigation in code.** Module 50 reports, for every "absent in R18" call,
whether the region falls near a contig boundary, and all such calls are reported
as `absent_or_unassembled`, never as `absent`.

---

## 3. Assumptions about analysis

### A-07 · CheckM2 substitutes for CheckM

**Implementation choice with biological consequence.** The 2020 paper used
**CheckM** with `taxon_set` and the Chlamydiae marker set, reporting 93.5%
completeness / 2.0% contamination for the complete assembly and 93.5% / 18.6%
for the draft. CheckM v1 is not an ARC module; CheckM2 is available via conda.

**These are different tools.** CheckM2 uses a machine-learning model rather than
lineage-specific marker colocalisation. Its numbers are *not* expected to equal
CheckM's and should not be presented as a reproduction of them.

**Decision.** Run CheckM2 and report its values as a *new* measurement.
Separately report the published CheckM values as published. Where feasible, also
run CheckM v1 in an Apptainer container to attempt true reproduction. **Do not
average, reconcile, or present one as the other.**

---

### A-08 · Best-hit screening alone does not establish HGT

**Assumption.** A BLASTP best hit to *Acanthamoeba* is a *candidate* signal,
never evidence of horizontal transfer.

**Why made.** Best-hit HGT screening has well-known failure modes: database
composition bias, differential rates of evolution, gene loss in relatives, and
contamination in the subject or the database.

This matters concretely here. Ishida et al. 2014's Table S2 reports that the
S13 LRR candidates' best eukaryotic hits are overwhelmingly to ***Micromonas*
sp. RCC299**, a marine green alga — not to *Acanthamoeba*. The 2020 paper's
F-box candidates best-hit *Acanthamoeba*. **Two analyses of the same organism
implicate two unrelated eukaryotic donors.** The most parsimonious reading is
not two transfer events from two lineages; it is that best-hit identity is
unstable with respect to database composition and query set.

**Affects.** Module 55 and every HGT claim.

**Impact if wrong.** The paper's central evolutionary narrative
(host→symbiont transfer, then tandem duplication) is unsupported.

**Required evidence before any HGT claim.** Module 55 will not emit an HGT call
on best-hit evidence. Each candidate requires: (a) a phylogeny with adequate
taxon sampling showing the symbiont sequence nested inside a eukaryotic clade
with support; (b) topology testing against a constrained vertical-inheritance
tree; (c) a compositional check (GC, codon usage) against the host genome; and
(d) an explicit statement of the alternative explanations not excluded.

**Sensitivity analysis.** The screen is run against both full `nr` and a
taxon-balanced custom database, and the two candidate lists are compared. Any
candidate appearing in only one is reported as database-dependent.

---

### A-09 · Replicate exclusion in GSE125876

**Assumption.** The original authors' exclusion of replicates whose "expression
profile did not match" was justified.

**Why made.** We reproduce the published analysis as published.

**Affects.** Module 85, and any statement about which genes are differentially
expressed between symbiont-present and symbiont-absent conditions.

**Impact if wrong.** Outlier exclusion on the basis of the measured variable is
the single most common route to an inflated effect. If the excluded replicates
represent real biological variation, the published DE set is optimistic.

**Confidence.** Low — "did not match" is not a stated, reproducible criterion.

**Sensitivity analysis — REQUIRED, not optional.** Module 85 runs three
analyses and reports all three side by side:
1. **As published** — excluded replicates omitted.
2. **All replicates** — nothing excluded.
3. **Leave-one-out** — each replicate dropped in turn.

The headline result is the overlap. Genes significant only in (1) are flagged
`exclusion_dependent` and may not be carried into candidate prioritisation
without that label.

---

### A-10 · Competitive mapping is required, and ambiguity must be reported

**Assumption.** Reads from a tri-partite infection must be mapped competitively
against amoeba, symbiont and *Legionella* references simultaneously.

**Why made.** Mapping to one reference at a time assigns reads from conserved
regions (rRNA, ribosomal proteins, housekeeping genes) to whichever reference is
offered. Between two intracellular bacteria in the same host, this is a real
risk.

**Affects.** Module 80, and every expression value downstream.

**Impact if wrong.** Systematic misassignment that mimics biology — e.g.
apparent symbiont "stress response" that is mis-assigned host or *Legionella*
signal.

**Mitigation.** Reads are mapped to a concatenated reference; multi-mapping
reads are counted and reported per feature as `ambiguity_rate`. Features above a
pre-registered threshold are flagged. The host reference used is Neff — a proxy
for the S13 system (A-02) but the genuine host for GSE125876.

---

### A-11 · ARC resource requests are guesses until piloted

**Implementation choice.** Every value in `config/arc.example.yaml` under
`resources:` is a starting point, not a measurement.

**Impact if wrong.** Wasted queue time and allocation; jobs killed at the
walltime limit after hours of work.

**Required action.** Pilot each rule on a reduced input, read actual usage back
with `sacct`, and replace the request. Procedure in `docs/03_arc_guide.md`.

---

## 4. Published-method discrepancies

**These are flagged, not resolved.** Where a discrepancy cannot be settled from
public information, it is reported as a discrepancy in the results.

### D-01 · Gene identifiers are offset by one between the paper and the deposited record

**Verified 2026-11-12.** On chromosome 1, MiGAP/paper `NCS13_1_N` corresponds to
INSDC `NCS13_1_(N−1)` for N ≥ 0002. On chromosome 2 there is **no offset**.

**Cause.** MiGAP, working on a linear representation, emits the CDS spanning the
circular origin as two features — `NCS13_1_0001.1` (1–1,537) and
`NCS13_1_2003.1` (2,586,588–2,586,667). The INSDC submission represents it as
one joined feature, `NCS13_1_2002`. The extra feature near the origin shifts
every subsequent MiGAP number. On chr2, MiGAP emitted only the larger fragment
of the equivalent origin-spanning CDS, so no shift occurred.

**Why it is dangerous.** The paper's central HGT candidate `NCS13_1_0051` is
INSDC `NCS13_1_0050`. INSDC `NCS13_1_0051` exists, is a real gene, and is
annotated **"F-box only protein 11"** — correct family, plausible, wrong gene.
Likewise the paper's `0055` is INSDC `0054`, while INSDC `0055` is annotated
"F-box/LRR-repeat protein 12-like protein". **The error produces results that
look right.**

**Resolution.** Not silently resolved: enforced. `25_build_id_crosswalk.py`
derives the mapping from coordinates and refuses to proceed if the observed
pattern contradicts the record above.

### D-02 · Chromosome 1 CDS count: 2003 published vs 2002 deposited

Table 2 reports 2003 CDS for chromosome 1; `AP017977.1` contains 2002. The
difference is exactly the origin-spanning CDS counted twice in the linear MiGAP
output. Both numbers are correct under their own convention. Reported as such;
neither is "corrected".

### D-03 · Pilon iterations: "six times" vs "five iterations"

The Methods state the contigs were revised with Pilon "until a plateau was
reached (six times)"; the Results state "after a plateau was reached following
the five iterations". Immaterial to anything reproducible here (the raw reads
are unavailable), but recorded because it bears on how precisely the assembly
procedure can be described.

### D-04 · AP017978 is a plasmid in the database and "chromosome 2" in the paper

ENA/INSDC: `AP017978.1`, **plasmid**, named **pS13**. The 2020 paper calls it
chromosome 2 throughout, and the MiGAP seqid is `NeoClamidia_S13.chr2.v13`. Same
molecule. The manifest carries both names; figures use "pS13 (chromosome 2)".

### D-05 · The annotation supplement is incomplete for non-CDS features

The PDF-rendered GFF3 contains all 2,175 CDS, but only 4 of 6 chr1 rRNA genes
(both 16S genes absent), none of the 6 chr2 tRNAs, and a partial chr2
ribosome-binding-site block (38 features spanning 2.8–62.4 kb of a 231.3 kb
replicon). Verified against the deposited records. Does not affect the
crosswalk, which is CDS-based, but means the supplement must never be used as a
structural-RNA source.

### D-06 · Two analyses of the same organism implicate different HGT donors

Ishida 2014 Table S2: the 30 LRR candidates best-hit *Micromonas* sp. RCC299
(a green alga) and *Nostoc punctiforme*. Yamagishi 2020: the F-box cluster
best-hits *Acanthamoeba*. Different gene sets and different databases, so not a
direct contradiction — but it is strong evidence that best-hit donor assignment
is unstable here. Carried into A-08.

### D-08 · "600 kbp shorter" contradicts the paper's own Table 2

The Discussion states that "the total size of the current assembly was 600 kbp
shorter than the previous one". Table 2 of the same paper gives 3,206,086 bp for
the draft and 2,817,974 bp for the complete assembly — a difference of
**388,112 bp**, not 600,000. The text overstates the reduction by about 55%.

The qualitative claim is unaffected: the draft is substantially larger than the
finished genome, and the excess is redundancy. Only the figure is wrong.
Reported as published, with the arithmetic shown.

### D-09 · The paper gives two different contig counts for the same draft

Introduction: "a draft genome composed of 3,206,086 bp with **1317 contigs**".
Figure 2 legend: "The previous draft genome assembly consists of **1342
contigs**".

The deposited accession range `BASK01000001-BASK01001342` implies 1342, and
module 30 counts **1342** in the downloaded WGS set. 1342 is therefore the
defensible number; 1317 appears to be an error or a reference to a pre-release
version. Neither is "corrected" — both are reported.

### D-10 · The deposited draft is 19 kb smaller than the published draft

Module 30, computing directly from the deposited sequences:

| | published (Table 2) | deposited (BASK01) | computed by module 30 |
|---|---|---|---|
| total bp | 3,206,086 | — | **3,187,074** |
| contigs | 1317 / 1342 (see D-09) | 1342 | **1342** |
| GC % | 38.2 | — | **38.0** |

Same contig count, 19,012 bp less sequence, and GC differing by 0.2 points. The
most likely explanation is that the record was revised after publication — WGS
sets are updatable — but that has not been confirmed, so it stands as an open
discrepancy rather than an explained one.

**Consequence:** any figure derived from the draft's *size* should cite which
source it came from. Gene-content comparisons are unaffected, because those come
from the complete assembly, which reproduces exactly: 2,817,974 bp, 2 sequences,
N50 2,586,667, GC 38.0% — matching Table 2 on every value.

### D-07 · The seqid in the supplement is misspelled

`NeoClamidia_S13.chr1.v13` (sic — "Clamidia"). Preserved verbatim in all
crosswalk files. Normalising it would break the join against the source.

---

## 5. Statistical claims this project will not make

1. **No genome-wide phenotype association.** There are three systems with a
   published *Legionella* outcome, in different hosts, measured with different
   assays. Any gene presence/absence pattern distinguishing them is confounded
   with phylogeny. The pipeline reports patterns; it does not test them for
   significance against phenotype.
2. **No causal gene attribution.** F-box, LRR, ankyrin and HGT candidates are
   hypotheses. The 2020 model (dominant-negative SCF interference) is explicitly
   labelled speculative by its own authors.
3. **No mechanism inferred from 16S co-occurrence.** Relative abundance is
   compositional; co-occurrence in a water system is not intracellular pairing.
4. **No claim that the LRR candidates are LRR proteins, or do anything.**
   Module 70 relocates gene models. A collapse of several draft fragments
   onto one closed-assembly locus is a statement about assembly and gene
   models only. It is not evidence of domain content, expression, or any
   role in *Legionella* inhibition.
5. **No claim of independent assembly validation.** The raw PacBio and MinION
   reads are unavailable. The bimodal genomic structure rests entirely on the
   original authors' data and is reported as their finding.

### D-11 · Ishida Table S2 mixes two gene-length conventions

The 30 LRR candidates do not share a length convention, and the split falls
exactly on a block boundary:

| rows | relation | reading |
|---|---|---|
| NEOS13_2442, _0718, _0110, _1509, _0001, _2799 (6) | `nuc = 3 x (pep + 1)` | stop codon counted |
| NEOS13_2805 - NEOS13_2828 (24, consecutive) | `nuc = 3 x pep` | stop codon not counted |

No row fails both. The clean split along consecutive RAST IDs suggests the two
groups were produced by different calls. **Not normalised.** Module 70 tests
both interpretations against the sequence for every row and records which one
located the feature, in `70_remap.tsv:recovery`.

### D-12 · Table S2's "contig number" column is UNRESOLVED (length reading refuted)

**Superseded by the ARC run of 2026-11-13.** The length reading below was
tested against the deposited contigs and FAILED: 3/30 values match an exact
contig length, against a chance baseline of roughly 10/30. Module 70 reported
UNRESOLVED and attempted no remapping, which is the gate working as intended.

The supporting argument given below was also wrong, and is kept visible rather
than deleted. It cited "every row satisfies `nuc_length < contig_value`, 30 of
30". That is vacuous: the smallest contig value is 501 and the largest gene is
402 bp, so the inequality cannot fail. A vacuous arithmetic fact was read as a
signal.

Current status: the column most likely indexes the PRE-FILTER ABySS contig set
(RAST was run before submission; 1342 contigs were deposited after a length
filter; the column reaches 3583). That set was never deposited, so the reading
is untestable from public data and the `NEOS13_*` namespace may be partly
irrecoverable. Module 70 now tests H1 (length), H2 (index into deposited
order), and states H3 (index into the pre-filter set) as untestable, each with
a chance baseline.

**Route that does not need the draft:** 15 of the 30 rows carry a named
eukaryotic BLAST hit in Table S2. Those can be relocated by searching the same
reference proteins against the closed assembly and requiring agreement on both
the hit and the peptide length. The 15 rows reading "|No hits found|" carry no
such handle.

#### Original (refuted) entry

The column ranges 501-3583 with all 30 values distinct, while the deposited WGS
set BASK01000000 contains 1342 contigs. The values therefore cannot be indices.
Every row satisfies `nuc_length < contig_value`, consistent with a length.

Module 70 **tests** this rather than assuming it, by checking each value against
the deposited contig lengths, and reports the count in `70_remap_report.txt`
(STEP 2). If fewer than 28/30 match, the module declares the candidates
unanchorable and attempts no remapping. The interpretation is therefore
recorded as evidence, not asserted.

### D-13 · The deposited 2014 draft carries no annotation

WGS set BASK01000000 was submitted as sequence only: its records carry a single
`/source` feature, no CDS and no `/locus_tag`. The `NEOS13_*` RAST identifiers
used throughout Ishida et al. 2014 exist nowhere in INSDC, so no identifier
lookup is possible and no crosswalk of the kind built in module 25 can be
constructed for this namespace. Sequence-level relocation is the only route,
which is why module 70 exists.

### D-14 · ORF length and strand are a weak key, and the pipeline measures it

Recovering a draft locus from contig + nucleotide length + strand is not an
identification. Module 70 computes an empirical null from the deposited contigs
themselves: roughly **one in five decoy contigs** also contains an ORF of a
given candidate's stated length and strand (reported per run in STEP 3, as the
figure depends on the contig set). Every qualifying ORF is therefore carried
forward as a query and the proteome search is what adjudicates; a `remapped`
verdict in `70_remap.tsv` always rests on a sequence hit, never on the length
match alone. An earlier draft of the module kept only unambiguous ORFs, which
in testing discarded true loci while admitting false ones.

### D-15 · Module 65 is Python, not R, and plots architecture, not synteny

The scaffold named this module `65_synteny_cluster.R`. Two deliberate changes:

**Language.** Module 28 established a matplotlib toolchain pinned to
`matplotlib/3.9.2-gfbf-2024a` and verified on ARC. Introducing R for a single
figure would add a second plotting stack, a second set of version pins and a
second class of toolchain failure, for no analytical gain. `R/4.4.1-gfbf-2023b`
remains pinned in `config/modules.yaml` for modules 75/85/95, which genuinely
need it.

**Content.** Cross-genome synteny requires the orthology of module 50, which is
not yet built, and is not what the 2020 paper's F-box claim rests on. The claim
is about domain architecture within one cluster, so that is what the figure
shows.

The figure plots E-value magnitude rather than presence/absence ticks, because
the paper's claim is a NEGATIVE one. Module 45 deliberately scans at `-E 1`
rather than at the Pfam gathering threshold; an empty LRR column at `E <= 1`
is evidence, whereas an empty column at the gathering threshold would not be.

Panel C compares each deposited INSDC product name against the measured
evidence for the domain that name asserts. `NCS13_1_0055` is deposited as
"F-box/LRR-repeat protein 12-like protein" -- a name transferred from a homolog
at submission, not a domain call on this protein. Where the scan does not
support the name, the figure says so.

### D-16 · A gitignored config file that renders only when absent cannot be updated

`workflow/profiles/arc/config.yaml` is rendered from `arc.template.yaml` and is
gitignored, so `git pull` never touches it. `run_workflow.sh` rendered it only
when it was **missing**. The consequence: any machine that had rendered once
could never pick up a later template change.

This silently dropped `use-envmodules: true` on ARC. Snakemake then ignored
every `envmodules:` declaration, and the two failure modes were not equally
visible:

| module | declares | behaviour without its module | what the run reported |
|---|---|---|---|
| 28 crosswalk_figure | matplotlib | `ImportError` | **FAILED** (visible) |
| 70 lrr_candidate_remap | hmmer | took its phmmer skip path | **"Finished job 9"** (invisible) |

The second is the dangerous one: a green run that searched nothing.

**Two fixes, because there were two faults.**

1. `run_workflow.sh` now renders on **every** run. The render script writes to
   a temp file, replaces the profile only when the content differs, and prints
   `*** PROFILE UPDATED` with the settings now in force when it does.
2. Module 70 now **exits 2** when phmmer is absent, rather than skipping. A
   self-describing skip is correct for an optional database that the user chose
   not to configure (module 45 and Pfam-A). It is wrong for a hard dependency
   the rule itself declares: that is a broken environment, and reporting it as
   success is the failure this pipeline exists to prevent.

**Outstanding, same class:** module 45 still skips if `hmmscan` is missing.
Absent Pfam-A is a legitimate configuration choice and should stay a skip, but
absent `hmmscan` is an environment fault and should fail like 70 does. Not yet
changed.

### D-17 · A rule's declared outputs and its written outputs must match, both ways

Module 65's DAG failed with `MissingInputException` on
`45_domains/cluster_architecture.tsv` -- a file module 45 genuinely produces,
lists in its own script header, and had never declared in its Snakemake rule.
Snakemake cannot route a dependency through a file it does not know about.

The mirror fault was present too: once declared, the rule's SKIP path wrote
only `domain_calls.tsv`, so a run without Pfam-A would have failed the rule for
a missing output -- in a configuration that is explicitly supported.

Both directions now hold, and the selftest asserts that every output module 45
declares exists after it runs, skip path included.

**This is the third bug of the same shape in one session** (see also D-16).
None was in an analysis; all three were in the machinery that moves work
between machines, and all three were silent until something downstream crashed:

| | silent symptom | surfaced as |
|---|---|---|
| stale rendered profile | envmodules ignored | module 28 ImportError |
| stale push in ship.sh | ARC ran old code | "No rule to produce fbox_cluster_figure" |
| undeclared rule output | DAG could not link 45 to 65 | MissingInputException |

The analysis modules carry gates, controls and self-describing skips. The
plumbing between them carried none. That asymmetry is itself a finding worth
carrying into the December 3 handoff, since a second team will exercise exactly
this machinery from a clean clone.

### D-18 · envmodules did not reach the Slurm jobs; rules load their own modules

Module 65 failed on a compute node with `ModuleNotFoundError: No module named
'matplotlib'` despite declaring `envmodules:` and despite the profile carrying
`use-envmodules: true`.

`scripts/06_check_compute_node_modules.sh` settled where the fault was NOT.
On a compute node, all four probed pins load and deliver working software:

| module | result |
|---|---|
| matplotlib/3.9.2-gfbf-2024a | matplotlib 3.9.2 |
| HMMER/3.4-gompi-2023a | phmmer ok |
| Biopython/1.84-foss-2024a | biopython 1.84 |
| BLAST+/2.14.1-gompi-2023a | blastp 2.14.1+ |

So the pins are correct and the stack is healthy. The mechanism did not fire.

**Why this is not only a figure problem.** `python3` on a compute node is
`/apps/common/software/Miniconda3/24.7.1-0/bin/python3`, an interpreter with
none of the EasyBuild packages. Every rule running bare `python3` depends on a
module actually being in effect.

**Fix.** `mload()` in the Snakefile returns a shell prefix that initialises
Lmod if the job shell lacks `module`, then loads the pinned names and FAILS
LOUDLY if the load does not succeed. Versions still come from
`config/modules.yaml`, so there is one source of truth. Applied to rules 28,
45, 65 and 70. The `envmodules:` declarations are kept: they document the
dependency and will work if the mechanism starts firing.

**Not diagnosed:** why Snakemake 8 did not apply `envmodules` to Slurm jobs.
It may be flag propagation to the remote invocation, or the deprecation of
`--use-envmodules` in favour of `--software-deployment-method`. Not chased,
because the explicit prefix removes the dependency entirely. If someone wants
to know, compare a generated job script against a local-executor run.

**Two probe bugs worth remembering,** since both produced confident wrong
answers about the site rather than about the probe:

- `module purge` before each load. On a hierarchical Lmod stack purge removes
  the modules that make everything else visible, so every later load fails
  with "not found".
- `err="$(module load X 2>&1)"`. `module` is a shell function applying its
  changes by `eval` into the current shell. Inside command substitution it
  runs in a subshell and every PATH/PYTHONPATH change is discarded. The load
  reports success and delivers nothing -- indistinguishable from a broken
  module stack.

### D-19 · The legacy expression layer is RETAINED (earlier exclusion REVERSED)

**Reversed 2026-11-14, same day it was written.** The exclusion below was
based on GSE54012 holding two arrays with n=1 per condition. That judgement
was made without ever opening Maita Table S1, which is the actual substance of
this layer. The table was then extracted and contains **nine arrays**:

| condition | arrays | dates |
|---|---|---|
| S13WT uninfected | 1 | — |
| S13WT + Lp666 (lp01) | 2 | 150526, 150619 |
| S13WT + Lp667 (lp02) | 2 | 150526, 150619 |
| S13WT + LpJR32 | 2 | 160126, 160211 |
| S13WT + **ΔdotA** | 2 | 160126, 160211 |

GSE54012 deposited 2 of those 9. Judging the layer by the GEO deposit was the
error, and it nearly cost the project its only entry-inhibition evidence.

**What the design supports.** The uninfected control is still a single array,
so there is no within-control variance and **no p-value is computable**. That
part of the original reasoning stands. But the design supports something the
two-array view could not: CONSISTENCY across two independent dates and across
three independent *Legionella* strains. A probe moving the same way in all of
them is a materially better candidate than one moving on a single array, and
that is a legitimate basis for PRIORITISATION, which is this layer's purpose.

**ΔdotA is the most valuable column in the project.** It is a Dot/Icm type IV
secretion system knockout. Comparing the wild-type strains against it
separates a response to *Legionella* being PRESENT from a response to
*Legionella* being VIRULENT. Nothing else in this project — genomic,
transcriptomic or ecological — can make that distinction.

**Linkage (data gap 2.2) is effectively demonstrated.** Probe identifiers are
shared verbatim: `CUST_3226_PI428887760` appears in both Table S1 and the
GSE54012 series matrix. Module 75 still runs its linkage test rather than
assuming this, but the namespace agreement is strong prior evidence.

**Copyright.** The source PDF is Elsevier, all rights reserved, and is not
committed. `scripts/15_extract_maita_table.py` is version-controlled; the
extracted TSV lives in gitignored `data_inbox/` and reaches ARC via ship.sh.

**The lesson worth keeping:** a dataset was nearly discarded on the basis of
its *deposit* rather than its *publication*, by an assessment that never
examined the primary artefact. The original exclusion follows, unedited.

#### Superseded exclusion, retained for the record

##### (original text)


**Decision taken 2026-11-14 by the project owner.** The GSE54012 / Maita
Table S1 layer is formally excluded from candidate prioritisation. Module 75
remains in the pipeline and reports the exclusion rather than being deleted,
so the decision stays visible in every run.

Two independent reasons, either sufficient on its own:

**1. No replication.** GSE54012 contains exactly two samples: `S13WT_Lp`
(GSM1305854) and `S13WT` (GSM1305855), one array each, 4,326 probes. With
n=1 per condition there is no within-condition variance, so no test statistic
can be formed. The layer can describe a difference between two arrays; it
cannot support any claim that the difference is reproducible, let alone
attributable to *Legionella*.

**2. Linkage was never proven.** Data gap 2.2 required reconciling GSE54012
against Maita Table S1 on sample counts, conditions, dates and probe
identifiers before the two could be merged. That reconciliation was never
completed, and Table S1 was never extracted from the (non-redistributable)
Maita PDF. Module 75's linkage test therefore never ran against real inputs.

Reason 1 is the decisive one: even had linkage been proven, two arrays cannot
carry an inferential claim, so the effort of closing gap 2.2 would not have
changed what the layer can support.

**What this costs.** S13 is the entry-inhibition system, and GSE54012 was its
only expression evidence. The project therefore has transcriptomic evidence
for the post-entry system (UWE25, GSE125876, n=2-3) and none for the
entry-inhibition system. Any comparison across stages of inhibition is
genomic and structural only. This asymmetry must be stated wherever the two
systems are discussed, and it is the single largest gap in the evidence base.

**What would reopen it.** A replicated S13 expression experiment, or the
discovery that GSE54012 is a subset of a larger replicated series.

### D-20 · DADA2 truncation is derived from the reads, at Q25 on the 25th percentile

**Decided 2026-11-14. User-confirmed: "Q25 is fine, it aligns with DADA2 and
is defensible."**

**The rule.** For each project, truncate forward and reverse reads at the last
cycle whose **25th-percentile** quality still meets **Q25**. The profile is
pooled across the runs within a project and computed by
`scripts/89_derive_truncation.py`.

**What this replaced.** Module 90 originally carried truncation lengths copied
from a worked example on a different dataset, and later stopped before
denoising entirely, describing the choice as "a judgement call, deliberately
not automated". Neither was acceptable. The first imported a parameter from
unrelated data; the second did not avoid the decision but relocated it
somewhere unrecorded, and left the project's only ecological layer permanently
unfinished.

**Why Q25.** It is DADA2's own convention, corresponding to roughly a 0.3%
base-call error probability — the point past which DADA2's error model begins
fitting sequencer noise as biological variation and emitting it as spurious
ASVs. Adopting a published convention is defensible in a way that a
project-specific threshold chosen to produce agreeable output would not be.

**Why the 25th percentile rather than the mean.** The mean is lifted by the
good reads at a cycle, so a position can look acceptable on average while a
quarter of reads there are poor. The percentile asks how bad the worse reads
are, which is what determines the error model's behaviour.

**Why per project and not globally.** PRJNA1242969 and PRJNA1229645 are
separate sequencing efforts. DADA2 learns one error model per batch; a shared
truncation would force one model across two error structures and charge the
mismatch to biology. They are never merged into one feature table.

**The overlap gate, which can veto the quality rule.** A truncation passing
Q25 can still destroy the forward/reverse overlap, after which pairs cannot
merge and most reads are silently discarded. The script measures amplicon
length empirically by trial merges on real pairs — the primer pair is not
recorded in either project's metadata, so the targeted region's length cannot
be assumed — and requires at least 20 bp of overlap (DADA2's minimum) and at
least 50% of trial pairs merging.

**When the gate fails, the module refuses.** It does not relax Q25 to make the
arithmetic work. Reads whose good-quality bases cannot span their amplicon are
a fact about the data that the operator needs to see, and tuning the threshold
until a merge succeeds would convert that fact into a quietly worse ASV table.
Both gates are exercised by planted-truth tests: a dataset built with a known
200-cycle quality cliff and a 300 bp amplicon recovers truncLen 200/200 and
amplicon 300; the same reads against a 450 bp amplicon are refused with no
parameters written.

**What would reopen it.** Recorded primer sequences for either project (which
would replace the empirical amplicon estimate with a known one), or a decision
to use a merge-free approach such as forward-reads-only denoising, which
trades amplicon coverage for independence from the overlap constraint.

**Amendment, 2026-11-15: how the amplicon length is measured.** The first
estimate ran trial merges on RAW reads with a 4% mismatch budget. That is
biased against merging here, because the overlap region sits in R2's 3' tail
-- the worst bases on the worst mate -- so true overlaps were rejected as
mismatches. The estimate now runs on permissively trimmed reads (Q20, which
removes the unusable tail at little cost in length) with a matched tolerance,
and reports BOTH figures so the difference is visible.

Two diagnostics were added for the same reason, that a single median is not
evidence:

- **Primer detection without knowing the primers.** A PCR primer is identical
  in every read, so its positions carry ~0 bits of entropy, while conserved
  16S still varies. An invariant 5' run of roughly 17-21 bases means primers
  are still attached, which inflates the measured construct by primerF +
  primerR and means DADA2 should be trimming them (`--p-trim-left-f/r`) so
  they do not enter the error model as invariant signal. Note this does NOT
  change the overlap arithmetic: read length and construct length both
  include the primers.
- **Length quantiles rather than a median.** A single amplicon should be
  tight. A p10-p90 spread over 30 bp indicates mixed amplicons, chimeras or
  spurious short overlaps, and the median should not be trusted.

Both are verified against planted data: a construct of 19 bp primer + 292 bp
insert + 20 bp primer is recovered as exactly 19 and 20 invariant bases and a
292 bp biological amplicon, and a primer-free construct reports none.

**Unresolved and deliberately not decided here:** taxonomic assignment needs a
pre-trained reference classifier, which is a large download and cannot be
fetched from a compute node. Module 90 accepts one via `--classifier` and,
without it, emits a labelled non-assignment rather than an empty taxa table —
an empty table would read as an absence of *Neochlamydia* and *Legionella*.
Which reference (SILVA, GTDB, Greengenes2) and which release is a scientific
choice, and is left open pending a decision.

### D-21 · Amplicon taxonomy uses SILVA 138, 99% OTUs, full-length

**Decided 2026-11-14. User-chosen reference: "use SILVA."** This closes data
gap 2.7. Artefact:
`https://data.qiime2.org/classifiers/sklearn-1.4.2/silva/silva-138-99-nb-classifier.qza`,
SHA256 `c08a1aa4...13616`, verified on download by
`scripts/87_fetch_silva_classifier.sh`.

**Full-length, not the 515F/806R region-trimmed classifier.** Neither Pruden
project records its primer pair — this is the same gap that forces module 89
to measure amplicon length empirically rather than assume the targeted
region. A region-trained classifier assumes V4, and applied to a different
region it does not fail: it emits confident labels for sequences it was never
trained on. QIIME 2 has also stopped shipping region-specific classifiers for
new releases and states full-length is generally sufficient. If module 89's
measured amplicon later turns out to match a known primer pair, a
region-trained classifier would be a modest accuracy gain and a reasonable
revision — but it is not available as a shortcut before that measurement.

**sklearn-1.4.2 build, matched to the module pin.** Classifier artefacts are
tied to the scikit-learn version they were trained with. `config/modules.yaml`
pins `QIIME2/2025.10-amplicon`; the sklearn-1.4.2 artefacts cover QIIME 2
2024.5 through 2026.1, so the pin is inside the supported window. **If that
pin is ever moved past 2026.1 the classifier URL must move with it.** The
failure mode is a version warning followed by degraded predictions, not a
clean error, which is why module 90 now counts classification failures
instead of swallowing them.

**99% OTUs, not a weighted variant.** The weighted classifiers are marked
EXPERIMENTAL and carry an environmental prior — human stool, or a "diverse"
mixture — that does not describe drinking-water distribution systems. A
mismatched prior shifts calls toward the training environment's taxa, which is
exactly the thumb on the scale this project cannot afford for *Neochlamydia*.

**Genus level and above only.** SILVA does not curate species-level taxonomy;
QIIME 2 states it may be unreliable and will be removed from future
classifiers. `scripts/91_taxa_of_interest.py` strips `s__` fields from the
taxonomy strings it emits, so an uncurated species call cannot later be quoted
from this project's output as though it had been measured. Genus is also the
rank the biological question needs.

**Integrity is verified, not assumed.** A truncated or substituted classifier
still loads and still produces confident-looking taxonomy, so the file's
existence is not evidence it is the right file; QIIME 2 separately warns that
classifiers execute code on load. The published SHA256 is checked before use,
a mismatching file is discarded rather than used, and both branches are
exercised in the selftest over a `file://` URL so the check is tested without
a 150 MB download.

**SILVA 138 is not the current release, and that is UNRESOLVED.** SILVA
released 144 on 26 August 2026. QIIME 2 distributes classifiers for it only
to 2026.4 and later, while this project is pinned to QIIME2/2025.10-amplicon,
so 144 is not reachable without either a newer module or training a
classifier locally with RESCRIPt. Whether ARC offers a newer QIIME 2 is a
fact about the cluster that no file in this repository could answer, so
`scripts/06_check_compute_node_modules.sh` now reports every installed
version of each pinned module (via `spider`, not `avail` -- see that script).
**Decision deferred until that probe runs.** Until then 138 is in use because
it is compatible and verified, not because it was judged current.

Two things to weigh when the probe returns. SILVA 144's prokaryotic sequences
are re-annotated against LPSN, which is good for a validly published genus
such as *Neochlamydia*. But SILVA states that eukaryotic sequences in 144
"have not yet been curated" -- so an *Acanthamoeba* call from 144 would rest
on uncurated eukaryotic taxonomy. Neither point is decisive on its own.

**The paper used SILVA 138.2, not 138.** Confirmed 2026-11-15 from the
supplementary information. Our 138 was chosen for compatibility with the
pinned QIIME 2, not as a match to the published method, and 138.2 revises
taxonomy in ways that can land precisely on environmental Chlamydiales genus
boundaries. Flagged as discrepancy 1 in
`docs/11_published_method_discrepancies.md` and tied to the deferred release
decision above; not silently resolved either way.

**What this does not resolve.** Classifier confidence is the classifier's own
posterior, not a p-value, and a genus call for an environmental Chlamydiales
at 16S resolution remains a call, not an identification. Co-occurrence
statements built on these labels stay bounded by D-20 and section 3.4: bulk
water, compositional, never intracellular pairing.

### D-22 · GTDB r220 runs as a disagreement flag, never as the reported taxonomy

**Decided 2026-11-14, user-chosen.** Module 90 classifies every ASV twice:
SILVA 138 (reported, D-21) and GTDB r220
(`https://data.qiime2.org/classifiers/sklearn-1.4.2/gtdb/gtdb_classifier_r220.qza`,
SHA256 `07aadcf7...4765f`). `scripts/92_taxonomy_crosscheck.py` compares the
two at genus rank and marks each focal ASV AGREE, DISAGREE, ONE_UNASSIGNED or
BOTH_UNASSIGNED.

**AGREEMENT IS NOT VALIDATION, and the output file says so in its own
header.** SILVA and GTDB draw on overlapping sequence records and share
systematic blind spots; two references can be wrong together for the same
reason. Nothing in this project may cite SILVA/GTDB concordance as support
for an identification. The cross-check buys one thing only: a cheap marker on
the subset of genus calls that should not be leaned on.

**Disagreement is the informative direction, because the two fail
differently.** SILVA is built from rRNA and covers uncultured environmental
lineages; GTDB is built from genomes and its nomenclature is phylogenetically
consistent where a genome exists. An ASV they place in different genera is
one where the 16S signal does not cleanly determine the answer.

**The expected pattern is structured, not random, and is not a defect.**
Environmental Chlamydiales are largely uncultured and therefore largely
absent from a genome-derived reference, so GTDB returning no genus where
SILVA returns *Neochlamydia* is the predicted result. It is reported as
ONE_UNASSIGNED rather than as a conflict. This is already visible in testing:
against stubbed classifiers, *Legionella* returned AGREE in both projects
while *Neochlamydia* returned ONE_UNASSIGNED in both — exactly the asymmetry
the construction of the two databases predicts.

**Comparison is at GENUS rank only.** GTDB renames the phylum (Chlamydiota
versus NCBI/SILVA's Chlamydiae) and reorganises some genera. Comparing higher
ranks would manufacture conflicts out of naming conventions. This is also why
GTDB is not a candidate for the reported taxonomy: adopting it would put a
nomenclature crosswalk between the amplicon layer and the NCBI-named genomic
layer in modules 50 and 60.

**Cost.** One extra ~150 MB verified download and one extra classify step per
project. If the GTDB classifier is absent, module 90 records the cross-check
as NOT RUN rather than reporting the absence of a comparison as agreement.

### D-23 · Amplicon reads are fetched from ENA, not through SRA-Toolkit

**Decided 2026-11-15 after every fasterq-dump job failed.**

**The data are not affected.** ENA, NCBI SRA and DDBJ are members of the
INSDC and mirror each other's submissions, so a run retrieved from ENA is the
same submitted data as the same accession retrieved from SRA. This is a
change of transport, not of source material, and the accessions in
`data_inbox/pruden_runs.txt` were verified against the BioSample tables
module 12 fetched from NCBI: all 147 match, with no extras and no gaps.

**Why the change.** `fasterq-dump <accession>` failed on every run in about
seven seconds with `cannot find '<run>' -> RC(rcVFS,rcQuery,...)`. The
accessions are valid, so the failure is in SRA-Toolkit's name-resolution
step, which depends on per-user state (`~/.ncbi/user-settings.mkfg`) that a
shared cluster may not have. Debugging invisible per-user configuration on a
cluster is a poor use of effort when a configuration-free route exists.

**What improves beyond "it works".**
- ENA publishes an md5 per file, so transfers are VERIFIED. A truncated
  download that still gunzips is otherwise indistinguishable from a complete
  one — the silent-success shape this project keeps encountering.
- No SRA-to-FASTQ conversion, so no multi-gigabyte scratch requirement. The
  bytes on the wire are the bytes on disk.
- No client configuration, so the login node and a compute node behave the
  same way. The previous design's failure differed between them for reasons
  that were invisible.

**A subtlety that would have corrupted data silently.** ENA sometimes lists
an unpaired FASTQ alongside the two mates. Taking the first two files
positionally would pair that orphan with mate 1 and produce a plausible,
wrong pair — no error, just bad reads feeding DADA2. The fetcher selects by
filename, and the selftest plants exactly this case.

**Now settled.** Compute nodes DO have outbound HTTPS: the first ENA fetch
job reached `www.ebi.ac.uk/ena/portal/api` and returned data. Pitfall 13's
claim that they do not was false, and is recorded there as a retraction with
this observation.

**The first attempt still failed, for an unrelated reason worth recording.**
The parser read ENA's columns positionally, but ENA returns `run_accession`
first whether or not it is requested, so `fields=fastq_ftp,fastq_md5` yields
three columns. The accession was read as a file path, and the script reported
"ENA lists no paired FASTQ for this run... this is a fact about the run" --
a confident, articulate claim about the data produced by a parsing bug. The
five planted test cases passed because the same wrong assumption wrote both
the parser and the fixture. Columns are now located by name, and the
selftest reorders them. See pitfall 16.

### D-24 · The analysis layer is bounded at modules 94 and 96

**Decided 2026-11-16, in response to a scope-creep concern raised after the
script count reached 44, nineteen of them added in two days.**

**What the count actually showed.** Of those nineteen, four are
infrastructure, six are data fetching, and nine are the amplicon layer. All
nineteen genomics modules predate that week. The growth was one new layer
plus the tooling to run it, not expansion across the project.

**The asymmetry that matters more than the count.** The project brief names
stage-specific inhibition of *L. pneumophila* as the primary phenotype. The
amplicon data cannot address it — it has no intracellular resolution
whatsoever (`docs/12` section 7). The amplicon layer had grown to thirteen
modules serving a supporting question while the primary phenotype is carried
by the genomics modules, which are complete. Left unchecked, the supporting
layer would have kept growing because it is the part with open questions.

**IN SCOPE, and nothing further without a new decision:**

- **94** reproduction of the published statistics. Built.
- **96** the co-occurrence model specified in `docs/12` section 5.
- the documentation backlog and pitfall 20, which close existing work.
- **SILVA 138.2**, trained locally. Retained under a tight scope because it
  bears on the project's central identification rather than on convenience:
  *Neochlamydia* currently rests on SILVA 138 alone, with GTDB assigning no
  genus to any of the seven ASVs, and 138.2 revises exactly the kind of
  genus boundary at issue (see `docs/11` section 1). It is also the leading
  candidate explanation for the residual reproduction gap in module 94.
- **ddPCR data**, requested from the authors. No build cost, and it is the
  only external check on whether 16S relative abundance tracks absolute
  abundance for these two taxa (SI Figure 6). Without it every
  relative-abundance statement in module 96 rests on an assumption nothing
  in this project tests.

**OUT OF SCOPE, recorded here so it stops being reconsidered:**

- **Community-level analysis** beyond the focal taxa. It would answer
  "compared to what?" — whether the *Neochlamydia*/*Legionella* pattern is
  distinctive or the whole community moves with copper. That is interpretive
  context, not a missing foundation, and the source papers already report it,
  so it can be cited rather than computed.
- **Reopening module 70.** Its UNRESOLVED verdict is a principled refusal to
  remap identifiers that chance alone would reproduce, not an unfinished
  task. It is also on the genomics side and buys the amplicon analysis
  nothing.

**What would reopen either.** For community analysis: a reviewer asking
whether the focal pattern is distinctive, or a module 96 result that only
makes sense against a community baseline. For module 70: the authors
supplying the pre-filter assembly, which would make the mapping a fact
rather than a guess.

### D-25 · The amplicon layer is complete. The project follows the S13 effector path.

**Decided 2026-11-16 after reading the main ES&T Letters article (Roman et
al. 2025), which had never been held locally — see `docs/06` 2.9.**

**Supersedes D-24 in part: module 96 is cancelled.**

**Why the amplicon layer is finished.** Module 94 reproduces the paper's
central claim exactly. The paper states two threshold results, and both
land: for Flint/Detroit bulk water, no sample has *Neochlamydia* > 0.0002
while *Legionella* > 0.002 (ours: 0 violations in 35), and for
copper-dosing, 43 of 45 samples satisfy the mutual-exclusion condition
(ours: 43/45). A matching count, not a coefficient that could drift into
agreement.

**Why nothing further is worth asking of it.** The pipe-material contrast
that looked novel is in the paper's discussion almost verbatim: *Legionella*
"was more successful at colonizing biofilm of Cu pipes, especially when fed
the more corrosive Flint water", and copper pipe "acted to suppress
*Neochlamydia*, providing the opportunity for *Legionella* to be elevated".
The authors also ran the log-ratio model, aggregated to the microcosm
correctly, and tested pipe material and source water by Kruskal-Wallis.
Module 96 would have fitted a better model to a question already answered.

**Where novelty is actually available.** The paper proposes a mechanism it
cannot test: the pattern is "consistent with recent pure culture studies
reporting that *Legionella* amoebic uptake may be inhibited when
*Neochlamydia* are established as amoebal endosymbionts" — that is König et
al. 2019, and uptake is a STAGE. The paper reaches the hypothesis and stops
at 16S, which has no intracellular resolution. The genetic basis of that
uptake inhibition is what this project holds and the authors do not.

**The gap, concretely.** `85_de/UWE25/de_results.tsv` carries an
`s13_ortholog` column that is EMPTY for all 23,736 rows. The bridge from
S13's effector candidates to UWE25's transcriptional response under
*Legionella* challenge was scaffolded and never built. Everything needed is
on disk and keyed on S13 locus tags: the F-box cluster
(`45_domains/cluster_architecture.tsv`), the LRR inventory
(`72_lrr_inventory`), the HGT candidates (`55_hgt/hgt_candidates.tsv`), the
orthogroup map (`50_orthology/`), and six DE contrasts including
symbiont-present with and without *Legionella* at 24 and 96 hpi.

**One blocker, and it is the silent kind.** Orthogroups carry UWE25's old
locus tags (`pc0756`); the expression table carries RefSeq tags
(`PC_RS08875`). Overlap across 4,375 proteins is ZERO. Joining them without
a crosswalk returns an empty table, which reads as "no effector candidate
responds to *Legionella*" — a strong negative result manufactured by a
namespace mismatch. RefSeq's annotation keys both via `old_locus_tag` and is
fetchable; compute nodes have outbound network (module 06, 2026-11-15).

**What this path can and cannot claim.** UWE25 is not S13: any S13 label on
an expression result is ortholog-mediated inference, already recorded in the
module 99 report. König's experiment is *Protochlamydia amoebophila* in
*Acanthamoeba*, a different symbiont from the one the microcosms measured.
Differential expression is not function. The output is a ranked candidate
list tied to a stage, not a demonstrated mechanism — which is exactly what
the standing instruction on presence-versus-function requires.

**One thing to check before leaning on the DE results.** 1,760 of 1,978
UWE25 genes are significant at padj < 0.05 — 89%. That is high enough to
suspect the contrasts are dominated by something other than the *Legionella*
challenge, and it should be explained before any candidate ranking derived
from it is reported.

---

### D-26 · Gap A closed: UWE25 namespace crosswalk built; HGT-linked candidates identified

**Date:** 2026-11-16  **Session:** rcw-01bq7jqnvjadid78wpvgpn6w

> **⚠ CORRECTED 2026-11-18 — HGT labels below are superseded.** Every
> "narrow-distribution, n_relatives = 1" label in this entry came from the
> module 55 self-hit bug (S13 was left in its own comparison panel; fixed in
> commit `2082327`). The crosswalk and join results are unaffected. See
> **D-26 amendment** at the end of this entry for the corrected candidate set.

**What was done.** `scripts/86_patch_uwue25_namespace.py` was run with
`--force-fetch` (fix: `rettype=gb` was replaced with `rettype=gbwithparts`
after the initial run fetched a 72-line CONTIG-only master record with no
CDS features).  The script fetched NC_005861.1 from NCBI, parsed 1,746 CDS
features with both `/locus_tag` (PC_RS\*) and `/old_locus_tag` (pc\*), and
populated the `s13_ortholog` column in `85_de/UWE25/de_results.tsv`.

**Join results.**
- Crosswalk size: 1,746 UWE25 proteins with both identifier sets
- gene_id resolved via crosswalk: 20,952 / 23,736 DE rows
- Rows with ≥ 1 S13 ortholog populated: 12,456 / 23,736 (52%)
- Remaining empty rows: UWE25-specific genes with no S13 counterpart (expected at genus level)

**Candidate intersections (key contrast:
`sym_present__lpn_present__96hpi_vs_sym_present__lpn_absent__96hpi`).**

| Candidate set | S13 genes | Sig. UWE25 orthologs (padj < 0.05) |
|---|---|---|
| F-box cluster | 14 | **0** |
| LRR inventory | 137 | **0** |
| HGT narrow/orphan | 78 | **6** (3 unique UWE25 genes) |

The F-box and LRR zeros are not a data failure — they reflect genuine
absence of those families from UWE25 orthology, consistent with those gene
families being S13-specific elaborations that distinguish entry-inhibition
from post-entry-inhibition.

**The 3 significant UWE25–S13 HGT-linked pairs.**

**(1) PC_RS06945 / pc1444 — HTH cro/C1-type domain-containing protein**
(UniProt Q6MB81; GO: DNA binding, transcription regulation)
log2FC = +1.37, padj = 9.1e-15, **UP** in Legionella co-culture at 96 hpi.
S13 partner: NCS13_1_1688 (109 aa, narrow-distribution, n_relatives = 1).
Candidate interpretation: a transcriptional regulator strongly and
specifically induced by Legionella in UWE25, sharing an orthogroup with an
S13 narrow-distribution gene. Candidate for a Legionella-responsive
regulatory axis conserved across both inhibition stages. Ortholog link is
inferential; function not experimentally validated.

**(2) PC_RS07845 / pc1639 — phospholipase A2** (EC 3.1.1.4; UniProt Q6MAN6;
GO: A2-type glycerophospholipase activity, lipid catabolism)
log2FC = −0.22, padj = 8.4e-4, **DOWN** in Legionella co-culture at 96 hpi.
S13 partners: NCS13_1_1636 (uncharacterized), NCS13_1_1637 (NB-ARC domain),
NCS13_1_1638 (hypothetical), NCS13_1_1640 (hypothetical, 1,129 aa);
all narrow-distribution, n_relatives = 1; genomic cluster on minus strand at
~2.1 Mb in AP017977.1, immediately upstream of integrase/transposase genes
(NCS13_1_1642–1644) — consistent with the HGT narrow-distribution call.
Candidate interpretation: PLA2 suppression during Legionella co-infection;
the S13 orthologs cluster with an NB-ARC signal-transduction domain protein.
PLA2 downregulation during intracellular infection is documented in other
systems. Ortholog link is inferential.

**(3) PC_RS03530 / pc0734 — F-box domain-containing protein** (UniProt Q6MD91)
log2FC = −0.27, padj = 1.3e-2, **DOWN** in Legionella co-culture at 96 hpi.
S13 partner: NCS13_1_1525 (annotated "Phosphofructokinase", 50 aa).
**Annotation caveat:** 50 aa is far too short for a phosphofructokinase
(canonical PFKs are 300–450 aa); this annotation is likely an artifact of
the draft-to-INSDC crosswalk and should not be cited without verification.
The functional link between pc0734 (F-box, SCF ubiquitin ligase substrate
receptor) and NCS13_1_1525 is therefore uninformative until the S13 gene's
annotation is resolved. F-box proteins modulate proteasomal degradation of
host targets — a recognized effector strategy in Chlamydiales.

**Flags carried forward.**
- NCS13_1_1525 annotation ("Phosphofructokinase", 50 aa) is implausible;
  do not cite without resolving.
- The S13 F-box and LRR families have zero UWE25 orthologs: they are
  S13-specific, supporting a stage-specificity hypothesis, but absence
  from UWE25 orthology does not confirm functional divergence.
- Gap B (Maita 2018 probe → INSDC locus tag crosswalk) remains open.
  The entry-inhibition expression layer cannot be overlaid until it is built.
- All candidates are ortholog-inferred; none are experimentally validated
  per the standing instruction in this register.

#### D-26 amendment (2026-11-18): corrected HGT classes

**Cause.** `scripts/55_hgt_screen.sh` excluded the query organism only if the
panel file stem contained `Neochlamydia_sp_S13`; module 50 writes it as
`Neochlamydia_S13.faa`. S13 therefore searched itself, every S13 protein's
best hit was itself (100% identity), and each gene's relative count was
inflated by one. Found by the independent evaluation
(`EVALUATION_HANDOFF_REPORT.md`, Finding 1); fixed in commit `2082327`
(exclusion on both spellings and on shared sequence IDs; self-hits
discarded). Module 55 re-run on ARC 2026-11-17 (job 8782053): 12 comparison
taxa, 0 self-hits.

**Corrected module 55 classes (2,174 S13 proteins).**

| Class | Before (bug) | After (fix) |
|---|---|---|
| orphan_candidate (0 relatives) | 1 | **78** |
| narrow (1 relative) | 77 | **74** |
| conserved (≥ 2 relatives) | 2,096 | **2,022** |

All 77 former "narrow" genes are orphan candidates. The 74 new narrow genes
were previously mis-called "conserved"; their single relative is
*Neochlamydia* TUME1 (46) or EPS4 (23) for 69 of them — most parsimoniously
genus-level sharing, not HGT — and Parachlamydia UV-7 (2), UWE25 (2) or
Protochlamydia R18 (1) for the other 5.

**Corrected candidate intersection** (`86_patch_uwue25_namespace.py` re-run
2026-11-18; key contrast, padj < 0.05). The narrow/orphan set is now 152 S13
genes (was 78). Five UWE25 genes are significant with a narrow/orphan S13
orthogroup partner (was 3):

| UWE25 gene | log2FC | padj | S13 partner(s) and corrected class |
|---|---|---|---|
| PC_RS05295 / pc1097 (Q6MC78, uncharacterized, 696 aa, no annotated domain) | **+5.39** | **5e-35** | NCS13_1_1247 — narrow (sole relative TUME1, 89% id) **[new]** |
| PC_RS06945 / pc1444 (HTH cro/C1) | +1.37 | 9.1e-15 | NCS13_1_1688 — **orphan** (was "narrow") |
| PC_RS03535 / pc0735 (Q6MD90, NACHT domain-containing, 1075 aa) | −0.35 | 1.3e-05 | NCS13_1_1526 — narrow (sole relative R18, 27% id) **[new]**; also NCS13_1_0799, _1528 (conserved) |
| PC_RS07845 / pc1639 (PLA2) | −0.22 | 8.4e-04 | NCS13_1_1636, _1637, _1638, _1640 — **orphan** (were "narrow"); NCS13_1_1634 — narrow, sole relative is pc1639 itself (35% id) **[new]** |
| PC_RS03530 / pc0734 (F-box) | −0.27 | 1.3e-02 | NCS13_1_1525 — **orphan** (was "narrow"); annotation caveat above stands |

UWE25 names for pc1097 and pc0735 were retrieved from UniProt on 2026-11-18
(Q6MC78, Q6MD90). The PLA2 (Q6MAN6) record also carries patatin, ankyrin
(PF00023, PF12796) and TPR Pfam domains -- relevant to the ankyrin-repeat
hypotheses elsewhere in this register, but a domain is not a function.
NACHT (Q6MD90) and NB-ARC (NCS13_1_1637) are both STAND-class P-loop NTPase
folds; that shared fold is noted, not interpreted.

**New flag — orthogroup vs DIAMOND disagreement.** NCS13_1_1688, _1636,
_1637, _1638, _1640 and _1525 are now orphan candidates (no DIAMOND hit at
E ≤ 1e-5 in any of the 12 relatives, including UWE25), yet OrthoFinder placed
each in an orthogroup with a UWE25 gene. OrthoFinder clusters on weaker and
transitive similarity, so these S13↔UWE25 links are weaker than the original
entry implied and must be described as orthogroup co-membership only, not
direct homology. In the PLA2 cluster, only NCS13_1_1634 has a direct
DIAMOND hit to pc1639. Gap D (nr screen, job 8802207) will test whether the
78 orphans have homologs outside the panel.

**Status of the narrative.** The PLA2/NB-ARC cluster and HTH regulator remain
candidates, but the supporting phrase "consistent with the HGT
narrow-distribution call" is withdrawn: the call was an artefact. Their
current status is "no detectable homolog in the 12-genome panel", which is
equally consistent with recent acquisition, rapid divergence, or panel
under-sampling. PC_RS05295 (+5.4 log2FC) is the strongest new link and is
unreviewed.

---

## D-27 — Gap B closed: Maita 2018 probe → INSDC locus tag crosswalk

**Date:** 2026-11-16
**Decision:** Build a probe-sequence-based crosswalk between the 165 virulence-dependent
Maita 2018 microarray probes and their INSDC locus tags on the finished AP017977.1
chromosome.  Implemented as `scripts/90_probe_locus_crosswalk.py`.
Output: `results_from_arc/90_probe_crosswalk/90_probe_locus_crosswalk.tsv`.

### Method

The GPL18161 platform table (Agilent-048216; inside `data_inbox/GSE54012_family` tar)
carries the 60-nt sequence for each CUST_* probe.  The AP017977.1 chromosome sequence
is available locally in `results_from_arc/35_dotplot/complete_concat.fasta`.
The script performs exact Python `str.find()` search (forward and reverse complement)
for each probe against the 2,586,667-nt chromosome.  Probes without an exact hit
fall back to a 1-mismatch brute-force scan.  Hits are mapped to CDS locus tags via
the 1-based coordinate intervals in `results_from_arc/25_crosswalk/crosswalk_s13_ids.tsv`.

No external alignment tools (BLAST, minimap2) are required.  Total runtime < 2 min,
single core.  NCBI and EBI network access are blocked in the development environment;
this approach is fully offline.

### Results

| Class | Count |
|---|---|
| Exact match → CDS | 134 |
| Near-exact (1 mismatch) → CDS | 2 |
| Hits genome, intergenic | 25 |
| No hit (even 1 mismatch) | 4 |
| **Probes with an INSDC locus tag** | **136 / 165 (82%)** |

**4 no-hit probes** (CUST_5480, CUST_5565, CUST_6257, CUST_3614) target draft Trinity
contigs c3561, c3526, c3565, c3333 — not incorporated into the finished chromosome.
Their gene targets are unresolvable from public data alone.  These probes are excluded
from any analysis requiring an INSDC locus tag.

**25 intergenic probes** hit the chromosome but fall outside all annotated CDS intervals.
They may target RNA genes, pseudogenes, or unannotated ORFs.  Retained in the TSV with
`match_type = intergenic`; not usable for protein-level comparisons.

**2 near-exact probes** (CUST_6581 → NCS13_1_1345; CUST_4207 → NCS13_1_0069) carry
one mismatch versus AP017977.1.  The mismatch is a draft-assembly SNP.  Both are
included in analyses with a note.

### Flags

- **Do not treat "intergenic" as biologically unimportant.** Intergenic probes may
  target functional non-coding loci; they simply cannot be compared at the protein level.
- **The 4 no-hit probes are a real gap.** 2.4% of virulence-dependent probes are
  unresolvable without the original Trinity draft assembly.  Flag if ever cited.
- **Gap B is now closed for the protein layer.** The 136 probes with locus tags
  can be joined to orthogroups.tsv, hgt_candidates.tsv, and de_results.tsv.
  The planned intersection (expression × orthogroup × HGT × UWE25 DE) is the
  logical next step (Gap C, not yet scheduled).

## D-28 — Gap C: Cross-layer intersection (probe expression × orthogroups × HGT × UWE25 DE)

> **⚠ CORRECTED 2026-11-18 — HGT layer re-run.** The HGT counts below
> (2/116) used the self-hit-contaminated module 55 output. Corrected value:
> **11/116**. A second bug (multi-gene orthogroups dropped from the DE join)
> changes UWE25 DE hits 51 → 53, significant 13 → 14, discordant 8 → 9. The
> 5 concordant genes are unchanged. See **D-28 amendment** at the end of
> this entry.

**Date:** 2026-11-16
**Script:** `scripts/91_cross_layer_intersection.py`
**Output:** `results_from_arc/91_intersection/91_cross_layer_summary.tsv` (116 rows)

### Method
Joined the 116 unique VD locus tags (from Gap B probe crosswalk, excluding 25 intergenic
and 4 no-hit probes) across four evidence layers:
1. **S13 microarray direction** (up/down from Maita 2018 expression overlay, col `direction`)
2. **OrthoFinder orthogroup** membership (from `orthogroups.tsv`, species = Neochlamydia_S13)
3. **HGT screen class** (from `hgt_candidates.tsv`, screen_class: conserved/narrow/orphan_candidate)
4. **UWE25 DESeq2** results (König 2019) at the stage-matched contrast
   `sym_present__lpn_present__96hpi_vs_sym_present__lpn_absent__96hpi`,
   joined via the `s13_ortholog` column pre-built in Gap A; padj threshold = 0.05.

Note: `de_results.tsv` stores each UWE25 gene twice per contrast (analysis = "published"
and "all" with identical values). Filtered to `analysis = "published"` to avoid
double-counting. Verified values are identical between the two rows.

### Results

| Layer | Count | % of 116 VD genes |
|-------|-------|-------------------|
| In an orthogroup (not singleton) | 111 | 95.7% |
| HGT narrow/orphan candidate | 2 | 1.7% |
| UWE25 DE hit at key contrast | 51 | 44.0% |
| UWE25 sig (padj < 0.05) | 13 | 11.2% |
| Concordant S13↑/UWE25↑ or S13↓/UWE25↓ | 5 | 4.3% |
| Discordant direction | 8 | 6.9% |

### Concordant candidates (5 genes)

| S13 locus tag | Product | Direction | UWE25 log2FC | UWE25 padj | Orthogroup |
|---------------|---------|-----------|-------------|-----------|-----------|
| NCS13_1_0335 | rRNA large subunit methyltransferase N2 | up | 1.645 | 1.4e-09 | OG0000874 |
| NCS13_1_1118 | UDP-3-O-[3-hydroxymyristoyl] N-acetylglucosaminyl deacylase | down | −0.529 | 3.2e-04 | OG0000226 |
| NCS13_1_0305 | Putative uncharacterized protein | down | −0.455 | 1.1e-03 | OG0000543 |
| NCS13_1_1137 | rRNA methylase, SpoU family | down | −0.303 | 2.4e-02 | OG0000220 |
| NCS13_1_0426 | Putative uncharacterized protein | up | 0.416 | 4.1e-02 | OG0000664 |

All 5 concordant genes are in the "conserved" HGT screen class (not HGT candidates).
No HGT narrow/orphan candidates had a UWE25 DE hit at this contrast.

### Caveats and assumptions
1. Concordance is correlative only. Both S13 (microarray, no replication) and UWE25
   (RNA-seq, replicated) are co-expression changes with LPN; neither establishes
   that the gene product mediates the inhibition phenotype directly.
2. The 8 discordant genes (opposite direction in S13 vs UWE25) may reflect genuine
   mechanistic divergence between entry-inhibition (S13) and post-entry inhibition (UWE25),
   or may reflect assay differences (microarray vs RNA-seq) or temporal shifts.
3. 65/116 VD genes have no UWE25 DE hit at the key contrast. These may be S13-specific
   effectors, genes below DE detection in UWE25, or genes with no UWE25 ortholog
   (5/116 not in an orthogroup; 10/116 singleton or absent in orthogroups.tsv).
4. The HGT 2/116 narrow/orphan overlap is too small for enrichment inference from the
   current set. *(Superseded: 11/116 after correction — still too small; see amendment.)*
5. All findings are **candidate hypotheses**. No functional validation has been performed.

#### D-28 amendment (2026-11-18): re-run against corrected module 55

`91_cross_layer_intersection.py` re-run 2026-11-18 after the module 55 fix
(D-26 amendment) and a re-patch of `de_results.tsv` by
`86_patch_uwue25_namespace.py` (see process note below). Same 116 VD genes;
orthogroup, UWE25-DE, concordant (5) and discordant (8) counts are
**identical** to the original run. Only the HGT layer changed.

| Layer | Original | Corrected |
|---|---|---|
| HGT narrow/orphan candidate | 2 (1.7%) | **11 (9.5%)** |
| — orphan_candidate | 0 | 2 |
| — narrow | 2 | 9 |

The 2 original "narrow" genes (NCS13_1_0103, NCS13_1_1181) are orphan
candidates (singletons in OrthoFinder too). Nine genes move from conserved to
narrow: NCS13_1_0078, _0288, _1254, _1485, _1602 (TUME1 only; all five share
OG0000733, so they are one gene family, not five independent signals),
_0758, _1321, _1828 (EPS4 only), and _0997 (Parachlamydia UV-7 only, 47% id —
the only one of the 11 whose sole relative lies outside *Neochlamydia*).

All 11 are **up** in the S13 microarray and **none** has a UWE25 DE hit at
the key contrast, so the conclusion "no HGT narrow/orphan candidate had a
UWE25 DE hit" still holds.

**Second correction (same day) — multi-gene orthogroups were dropped.**
`load_de()` in module 91 keyed UWE25 hits on the whole `s13_ortholog`
string. When a UWE25 gene's orthogroup holds several S13 genes that string
is `NCS13_1_a;NCS13_1_b`, which matches no single locus tag, so 74 of the
1,038 linked UWE25 rows in the key contrast were invisible. Fixed by
splitting on `;`. Corrected totals (the 5 concordant genes are unchanged):

| Layer | Before fix | After fix |
|---|---|---|
| UWE25 DE hit at key contrast | 51 | **53** |
| UWE25 sig (padj < 0.05) | 13 | **14** |
| Discordant | 8 | **9** |

The two genes that gained hits: NCS13_1_0970 (S13 down; 2 UWE25 genes,
not significant → indeterminate) and NCS13_1_1149 (S13 down; PC_RS01835 and
PC_RS01840, mean log2FC +3.8, min padj 4e-38 → discordant). No previously
reported value changed. The 11/116 overlap is still too small, and too
dominated by one orthogroup, for enrichment inference.

The `hgt_best_hit_taxon` column is now the best hit among the 12 panel
relatives (all Chlamydiales). The script docstring's description of it as
"best non-chlamydial BLAST hit" is inaccurate and should not be quoted.

**Process note.** `ship.sh --no-run` re-syncs `results_from_arc/` from ARC,
and ARC's `de_results.tsv` predated the local module 86 patch, so the pull
silently reset `s13_ortholog` to empty and the first 91 re-run reported
0 UWE25 DE hits. **Resolved structurally (same day):** modules 86, 90 and
91 are now Snakemake rules (`workflow/rules/91_integration.smk`) in the
default target; 86 writes a new file, `de_results_s13.tsv`, instead of
patching module 85's output; its crosswalk is version-controlled at
`config/uwe25_locus_crosswalk.tsv` (no network on compute nodes); and 91
exits with an error on an unpatched DE table or a pre-fix HGT table rather
than reporting zeros. No manual re-run is needed after a pull.

---

## D-29 — Gap D: nr screen of the 78 orphan candidates (first run void; re-run 2026-11-19)

**Date:** 2026-11-18
**Scripts:** `scripts/95_extract_hgt_proteins.py` (query), `scripts/95_hgt_nr_screen.sh`
(sbatch BLAST), `scripts/96_nr_summarise.py` (summary)

### What happened
Job 8802207 (blastp vs local nr, 78 queries; 3 h 59 min, peak 119.4 GB of 120 GB)
completed with RESULT: PASSED, but two independent faults made its result void.

1. **Summary fault.** BLAST returned `N/A` in `sskingdoms`/`sscinames` for all 53,744
   hits (taxdb not found via `$BLASTDB`), and the inline summary read "no kingdom" as
   "not Bacteria": 78/78 "out_of_clade". Replaced by `96_nr_summarise.py`, which bins
   hits by `staxids` lineage from NCBI taxdump (Chlamydiota 204428 / other Bacteria /
   Eukaryota, Archaea, Viruses), drops S13's own entries, classifies on the best
   non-self hit, and stops if > 5% of hits are unresolved (0.2% here).
2. **Query fault (worse).** `95_extract_hgt_proteins.py` translated each candidate from
   genome coordinates, looking it up in the crosswalk by **MiGAP ID**; module 55's
   candidates are **INSDC locus tags**, and on chromosome 1 INSDC NCS13_1_N =
   MiGAP NCS13_1_(N+1). Every chromosome-1 query was the previous gene's protein
   under the candidate's label (e.g. "NCS13_1_1525" was 156 aa = NCS13_1_1524; the real
   NCS13_1_1525 is 50 aa). **77/78 queries were the wrong protein.** Found because
   query lengths did not match the labelled genes. This is the namespace trap the
   register already flags for MiGAP/INSDC; it was reintroduced by a hand-written step.

The re-summarised (but wrong-protein) counts -- 9 s13_only, 65 in_clade_top, 3
out_of_clade_bacteria_top, 1 out_of_clade_nonbacterial_top -- **must not be cited**,
nor the inference that the EPS4/TUME1 panel proteomes are incomplete, which rested on
them. Only NCS13_2_0048 (chromosome 2, no offset) was screened correctly: s13_only.

### Fix
- `95_extract_hgt_proteins.py` now takes sequences from `40_harmonized/panel_proteins.faa`
  by INSDC locus tag -- the exact proteins module 55 screened -- with no translation or
  namespace conversion, and stops if any length disagrees with `id_map.tsv`.
- The query FASTA is a workflow output (rule `hgt_nr_query`, default target), so it is
  rebuilt whenever module 55 changes. The sbatch job reads it from `$SCRATCH/results/95_hgt_nr/`
  and writes there; `ship.sh` pulls the results.
- The hand-built query FASTAs formerly tracked under `results_from_arc/95_hgt_nr/` are
  untracked; local copies renamed `*_WRONG_PROTEINS_job8802207.faa`.

### Re-run (job 8823297, 2026-11-19) — the valid result

Query built by rule `hgt_nr_query` and checked before submission (78 sequences;
NCS13_1_1525 = 50 aa, its true length). blastp vs local nr, E ≤ 1e-5, max 500 targets;
1 h 38 min wall, 180 GB requested. Sanity: no alignment extends past its query's true
length. 41,279 hit rows; 4,382 S13 self-hits dropped; 36,897 non-self hits binned,
0 unresolved. Outputs: `results_from_arc/95_hgt_nr/95_nr_summary.tsv` and
`95_nr_summary_report.txt` (pulled from scratch; not version-controlled).

| Class (best non-self hit) | Genes |
|---|---|
| s13_only — no hit in nr outside S13 | **30** |
| in_clade_top — best hit in Chlamydiota | **41** |
| out_of_clade_bacteria_top | **5** |
| out_of_clade_nonbacterial_top | **2** |

**s13_only (30).** About 20 are short hypotheticals (49–80 aa) — plausible
gene-prediction artefacts as much as novel genes. They include NCS13_1_1525
("Phosphofructokinase", 50 aa), which supports the annotation-artefact reading in D-26.
Ten are in the region NCS13_1_1397–1424 (AP017977.1:1,793,196–1,813,201, ~20 kb):
NCS13_1_1397, 1398, 1399, 1404, 1405, 1413, 1414, 1415, 1423, 1424 (60–442 aa, all
"hypothetical protein"). The region is **not** uniformly S13-specific — the other 18
genes in that range are conserved (17) or narrow (1) in the panel — so it is a cluster
of S13-only genes interleaved with conserved ones, not a demonstrated island. It is
the most concentrated S13-only signal in the genome and is unexamined (no GC/codon,
mobile-element or synteny analysis yet). Also s13_only: NCS13_1_0103 and NCS13_2_0048.

**out_of_clade (7) — none is a clean call.** For 6 of 7 the best out-of-clade bitscore
is within 1–22 points of the best Chlamydiota bitscore (a near-tie):

| Gene | aa | Best hit (bin) | id % | Bits: in-clade / other bact. / non-bact. |
|---|---|---|---|---|
| NCS13_1_0277 | 93 | *Tannerella forsythia* (bact.) | 43.3 | — / 62 / — |
| NCS13_1_0706 | 75 | Verrucomicrobiota bacterium | 40.5 | 66 / 67 / 56 |
| NCS13_1_1529 | 377 | *Vitiosangium cumulatum* | 53.3 | 368 / 390 / 367 |
| NCS13_1_1530 | 552 | *Azospirillum argentinense* | 38.2 | 361 / 368 / 271 |
| NCS13_1_1531 | 899 | *Entomortierella beljakovae* (non-bact.) | 23.6 | 88 / 113 / 115 |
| NCS13_1_1636 | 362 | *Owenia fusiformis* (non-bact.) | 33.0 | 231 / 217 / 234 |
| NCS13_1_1688 | 108 | Verrucomicrobiota bacterium | 95.5 | 130 / 131 / 56 |

Only NCS13_1_0277 lacks any Chlamydiota hit, and its evidence is weak (E = 1.5e-9,
4 taxa). NCS13_1_1688's 95.5% identity to an entry labelled "Verrucomicrobiota
bacterium" is typical of a metagenome bin carrying chlamydial sequence — not checked.
NCS13_1_1529–1531 are adjacent (1,955,111–1,960,663, +), ~10 kb from NCS13_1_1525–1526.
Per module 95: an out-of-clade best hit is a reason to build a gene tree, never an HGT call.

**in_clade_top (41).** Best hits: *Neochlamydia* TUME1 10, AcF84 9, EPS4 8, AcF95 5,
AcF65 5; other Chlamydiota 4. Median identity 89%. 23 have their best relative in
*Neochlamydia* strains absent from the panel — a panel-sampling gap. **Flag:** 18 have
their best hit in EPS4 or TUME1, which ARE in the panel (10 at ≥ 90% identity). Module
55's DIAMOND search at E ≤ 1e-5 should have found these if the panel proteomes contained
them, so the EPS4/TUME1 predicted proteomes may lack these genes. Untested; check with
tblastn of those 18 against the EPS4/TUME1 nucleotide assemblies before relying on any
module 55 "narrow"/"orphan" call or on orthogroups involving those strains.

### Consequences for D-26 / D-28
- NCS13_1_1688 (partner of the HTH regulator PC_RS06945): near-tie, close relatives in
  nr — not S13-specific.
- PLA2 cluster: NCS13_1_1637, 1638, 1640 have *Neochlamydia* AcF65 relatives
  (in_clade_top); NCS13_1_1636 is a three-way near-tie. No member is S13-specific.
- NCS13_1_1525 (F-box link): s13_only, but 50 aa and implausibly annotated; the link
  stays uninformative.
- D-28 VD orphans: NCS13_1_0103 s13_only; NCS13_1_1181 in_clade_top (AcF84, 92%).
- Net: no D-26 link rests on a well-supported S13-specific gene.

### Status
Gap D is answered for the 78 orphan candidates. Open follow-ups, none started: (1) gene
trees for the 7 out-of-clade near-ties; (2) tblastn check of the 18 EPS4/TUME1 best
hits against the panel assemblies; (3) characterisation of the NCS13_1_1397–1424
region; (4) nr screen of the 74 narrow genes, if wanted. All of the above are
hypotheses; none is functional evidence.

