> **Scope note.** This document was written for the full *Neochlamydia*–*Legionella* project. This repository holds only the replication arm (modules 10–45 and 65), so some entries below refer to modules that are not present here. Nothing has been edited out: an entry you cannot find in the code is in the full project, not missing from this one.

# Study plan

## 1. The question

Two chlamydial endosymbionts of *Acanthamoeba* both protect their host from
*Legionella pneumophila*, and they do it at **different stages of the infection
cycle**. *Neochlamydia* S13 blocks the pathogen from getting in. *Protochlamydia
amoebophila* UWE25 lets it in and then prevents it from becoming infectious
again. A third system, *Protochlamydia* R18, shows no protection at all.

That is a natural experiment in symbiont-mediated defence, and the question this
project asks is:

> **Do symbiont genomes differ in ways that track the *stage* at which they
> inhibit *Legionella*, rather than merely tracking whether they protect?**

The honest answer at the outset is that three systems cannot settle this. What
three systems *can* do is generate well-specified candidates and establish the
machinery — identifier integrity, phenotype labelling, evidence standards — that
makes the comparison meaningful when more systems are added.

## 2. Hypotheses

**H1 (entry inhibition is host-surface-mediated).** S13's effect is a property of
the host cell's phagocytic surface, not of direct contact between symbiont and
pathogen. *Support:* S13-bearing amoebae take up *E. coli*, *Parachlamydia* Bn9
and Mimivirus normally, and *Legionella* that does get in grows normally; the
symbiont's own transcriptome barely responds (Maita 2018). *Genomic prediction:*
enrichment in secreted/surface-interacting effectors over machinery for direct
antagonism. *Falsified by:* finding dedicated antibacterial systems in S13 and
not in the comparators.

**H2 (post-entry inhibition is developmental interference).** UWE25 acts on the
*Legionella* replicative-to-transmissive transition. *Support:* uptake explicitly
unimpaired, 4-fold fewer progeny released, released cells significantly less
infectious, flagellar and PHB programmes not engaged (König 2019).
*Genomic prediction:* effector repertoire oriented to host-vacuole and nutrient
control rather than to surface remodelling.

**H3 (the F-box expansion is a candidate entry-inhibition determinant).** The
14-gene tandem F-box array in S13 — F-box domain retained, LRR/WD substrate-
binding domains absent — is a candidate for interference with host ubiquitination.
**This is the 2020 paper's hypothesis and remains a hypothesis.** The original
authors state it speculatively, and nothing in this pipeline tests it
functionally.

**H4 (the LRR candidate set is tractable).** The 30 LRR genes of Ishida 2014 can
be remapped onto the complete assembly and narrowed by convergent evidence to a
short list worth functional testing.

## 3. Operational definitions of the stage labels

A stage label is a property of a **host–symbiont–pathogen system**, not of a
genome. Assignment requires a published assay, not an inference from outcome.

| Label | Required evidence | Satisfied by |
|---|---|---|
| `entry-inhibition` | Direct measurement of uptake showing reduction, AND evidence that post-entry growth is unimpaired | Maita 2018: GFP-*Legionella* cluster counts at 2–18 h, CFU to 4 d, TEM, 2D-DIGE actin |
| `post-entry-inhibition` | Direct measurement of uptake showing NO reduction, AND a defect demonstrated at a later stage | König 2019: CFU/amoeba and % infected at 2 hpi; progeny counts and infectivity at 96 hpi; dual RNA-seq at 24/96 hpi |
| `no-demonstrated-protection` | A protection assay was performed and did not show protection | Ishida 2014 |
| `unknown` | No published *Legionella* outcome | genome-only panel members |
| `direct-antagonism` | Antagonism shown without an amoeba host | separate exploratory set |

Confounds carried into every comparison: the two positive systems differ in host
background, *Legionella* strain, MOI, temperature and readout. See
`05_assumptions_register.md` A-05.

## 4. Ordered workflow

```
  MANUAL INPUTS                 PUBLIC DATA
  (publisher PDFs)              (ENA / NCBI, fetched on ARC)
        |                             |
        v                             v
  20 extract PDF annotation     10 fetch reference data
   [GATE: CDS must reconcile]    [GATE: lengths must match]
        |                             |
        +-------------+---------------+
                      v
             25 build ID crosswalk
             [GATE: every CDS maps, offset pattern verified]
                      |
    +-----------------+------------------+------------------+
    v                 v                  v                  v
 30 assembly QC   40 harmonize       70 LRR remap      80 RNA-seq map
 35 dot plot          |              (Ishida 30)       85 DE + sensitivity
                      v                                    [CONDITIONAL]
              45 domain scan
              50 orthology                            90 16S amplicon
              55 HGT screen                              [CONDITIONAL]
              60 phylogenetics
              65 cluster synteny
                      |
                      +------------------+------------------+
                                         v
                                  95 figures
                                  99 methods / results / limitations
```

Nothing crosses the gate line without a verified identifier. That is the single
structural decision this pipeline is built around, and
`05_assumptions_register.md` D-01 explains why.

## 5. What gets reproduced, what is new, what stays a hypothesis

**Reproduced from deposited data:** CDS inventory and genome statistics
(Table 2); the draft-vs-complete redundancy pattern (Fig. 2); the F-box cluster's
structure and domain composition (Fig. 4); the taxonomic distribution of
homologs (Table 3); completeness/contamination, with the CheckM/CheckM2 caveat.

**Not reproducible — stated, not worked around:** anything requiring the raw
PacBio/MinION reads. The bimodal genomic structure is reported as the original
authors' finding. No independent validation is claimed.

**New:** the stage-of-inhibition framing and manifest; the verified three-way
identifier crosswalk; HGT candidates tested phylogenetically rather than by best
hit; the replicate-exclusion sensitivity analysis on GSE125876; the sequence-level
remap of the 30 LRR candidates onto the complete assembly.

**Hypotheses, labelled as such:** everything about mechanism.

## 6. Deliverables and dates

| Date | Deliverable |
|---|---|
| Dec 1 | 10-minute talk |
| Dec 3 | Another team reruns this code — the real reproducibility test |
| Dec 8 | Peer evaluation |

Readiness for Dec 3 is measured by `04_qc_checklist.md` Gate 8.
