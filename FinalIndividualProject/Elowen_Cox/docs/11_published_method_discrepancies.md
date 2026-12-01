> **Scope note.** This document was written for the full *Neochlamydia*–*Legionella* project. This repository holds only the replication arm (modules 10–45 and 65), so some entries below refer to modules that are not present here. Nothing has been edited out: an entry you cannot find in the code is in the full project, not missing from this one.

# Where this pipeline differs from the published method

Standing instruction: flag published-method discrepancies explicitly rather
than silently resolving them. Each entry states what the paper did, what we
do, and whether the difference can move a result.

## 1. SILVA release — 138 (ours) vs 138.2 (paper). OPEN.

The paper assigned taxonomy against **SILVA 138.2** 99% OTUs. D-21 selected
the QIIME 2-distributed **SILVA 138** full-length classifier, because it is
the build matching our pinned QIIME 2 (sklearn-1.4.2, covering 2024.5-2026.1).

**Can it move a result?** Yes, in principle, and specifically for this
project's central taxon. 138.2 revises taxonomy relative to 138, and
*Neochlamydia* sits among closely related environmental Chlamydiales whose
genus boundaries are exactly the kind of thing a release revision adjusts. A
genus call that differs between releases is not a detail here.

**Why it is not simply changed.** SILVA distributes 138.2 classifiers for
QIIME 2 2026.4+, and we pin 2025.10. Module 06 now reports every installed
QIIME 2 version, so whether a newer module exists on ARC is answerable. Until
then this is a known, stated difference rather than a silent one.

## 2. QIIME 2 version — 2025.10 (ours) vs 2020.6 (paper). ACCEPTED.

Five years of releases separate these. DADA2 parameter defaults, chimera
removal and the classifier interface have all changed.

The interface has moved too, not only the behaviour: 2025.10's
`dada2 denoise-single` and `denoise-paired` require an
`--o-base-transition-stats` output that did not exist in 2020.6. That is a
mandatory option rather than an optional extra, so a command written against
the paper's version does not run at all on ours.

**Can it move a result?** Yes, modestly and unpredictably. Reproducing a 2020
software stack exactly is not practical on a current cluster, and would mean
abandoning the verified classifier artefacts. We accept the difference and
state it. Where our genus-level conclusions agree with the paper's, that
agreement is across two software generations, which is a stronger result than
agreement within one.

## 3. Truncation lengths — derived (ours) vs unpublished (paper). UNAVOIDABLE.

The paper reports quality filtering and DADA2 denoising but **does not state
truncation lengths**. They cannot be matched because they were never
published.

D-20 therefore derives them from the reads: the last cycle whose 25th
percentile still clears Q25. This is a documented, reproducible rule rather
than a guess, but it is OUR rule, not theirs, and ASV boundaries depend on
it. Any ASV-level disagreement with the paper may originate here and cannot
be attributed further.

## 4. Reverse-read usability — an open decision, not a difference yet.

With 515F-926R the amplicon is ~373 bp primer-trimmed, and these are 2x301
reads. Reverse quality collapses: at Q25 the reverse read is usable to base
173 in PRJNA1229645 (75 bp overlap, 92.8% merging — fine) but only to base
103 in PRJNA1242969, which leaves -66 bp and cannot merge.

The paper does not say how it handled this, so there is nothing to match.

**Resolved 2026-11-15 by running both and comparing, rather than choosing.**
**Both treatments are applied to BOTH projects**, identically:

- `paired_relaxed` — the highest quality floor that still clears the overlap
  and merge gates, with `maxEE_r` loosened to 5.0. This is DADA2's own
  documented route: its tutorial's remedy for poor reverse reads is to loosen
  `maxEE`, "perhaps especially on the reverse reads", not to discard them.
- `single` — forward reads only at Q25, no merge required. Widely used in the
  field (the Earth Microbiome Project sequences V4 single-end) and the more
  conservative fallback, though DADA2's FAQ mentions forward-only as a
  diagnostic rather than a prescribed workflow.

`scripts/93_treatment_sensitivity.py` compares genus-level relative
abundances per sample between them. If *Neochlamydia* and *Legionella* agree,
the result does not depend on the choice — a stronger claim than either
treatment alone supports. If they disagree, that is reported as a limit on
how firmly the measurement is established.

**Agreement is not independent replication.** Both treatments analyse the
same reads, with the same primers, reference and classifier, so they can be
wrong together. What the comparison bounds is the influence of one decision.

**The treatment is a pipeline-level choice, not a per-project rescue.** An
earlier version let each project's failure mode pick its own strategy, so
PRJNA1229645 ran paired and PRJNA1242969 forward-only. That was wrong: any
difference between the two studies would then have been indistinguishable
from a processing artifact, which is precisely the confounder a two-study
comparison must avoid. The paired floor is now the highest at which EVERY
project clears the overlap and merge gates, and both strategies run on both
projects.

What legitimately still differs per project is the truncation LENGTH, since
it is derived from each run's own quality profile. That is not an
inconsistency: DADA2 learns error models per sequencing run, and a shared
length would over-trim one run and under-trim the other. The rule, the
quality floor, the maxEE settings and the strategy are identical; only the
numbers the rule produces differ, because the data differ.

If no floor works for every project, the paired treatment is dropped
entirely rather than applied to some projects and not others.

One correction this surfaced: DADA2 requires `20 + biological length
variation` nucleotides of overlap, not a flat 20. The amplicon spans
370-374 bp, so the real floor is 24 bp. Module 89 measures the variation and
applies the rule as written.

## 5. Normalisation — total sum scaling (paper) vs compositional caution (ours)

The paper normalises genus proportions to sequencing depth by total sum
scaling. `scripts/91_taxa_of_interest.py` reports relative abundances and
states in its output that they are compositional and must not be correlated
directly.

These are not in conflict — TSS produces exactly the proportions we report —
but the paper proceeds to differential abundance from there, and we do not.

## 6. Differential abundance — DESeq2 on rarefied reads (paper). IN SCOPE.

The paper runs DESeq2 with Wald tests on reads rarefied to the lowest common
depth (6,842 copper-dosing; 10,017 Flint/Detroit).

This combination is methodologically contested: rarefying discards data to
equalise depth, while DESeq2's model already accounts for depth through its
size factors, so the two corrections overlap. The paper's own reference list
cites McMurdie and Holmes, whose argument is against rarefying for this
purpose.

**Status changed 2026-11-15.** This analysis is now in scope: the project
reproduces the published differential-abundance result as a validation step
before building anything new on the pipeline. See
`docs/12_amplicon_analysis_guide.md` section 4.

The contested choice is not resolved by running it. It is run **both ways** —
on rarefied counts to match the paper, and on unrarefied counts with DESeq2
size factors doing the normalisation — and both are reported. Agreement
between them makes the dispute moot for this dataset; disagreement is itself
a result, and measures how much of the published finding depends on the
normalisation rather than on the samples. Neither is reported alone.

## 7. Replication — the paper's unit and ours agree; the ARCHIVE does not say so

Both studies replicate at the level of the microcosm (15 jars; 35
microcosms). The deposited runs are repeated measures of those units across
sample medium, coupon position and collection date. See
`docs/10_pruden_study_design.md`. Nothing in the archive metadata states this
directly, which is why it had to come from the paper, and why module 90
refuses to run without a replicate-structure column.

## 8. R version — 4.5.2 (ours) vs 4.2.2 (paper). ACCEPTED.

The paper analysed in **R 4.2.2**. ARC does not carry it: spider lists
4.3.2-gfbf-2023a, 4.4.2-gfbf-2024a and 4.5.2-gfbf-2025b. We run **4.5.2**,
with DESeq2 1.50.2, glmmTMB 1.1.15.2 and zCompositions 1.6.2, installed by
`scripts/04_install_r_packages.sh` and verified importable on a compute node.

4.4.2 was tried first and abandoned on evidence rather than preference. CRAN
no longer serves a `Deriv` build for it, which cascades — doBy needs Deriv,
lme4 needs doBy, glmmTMB needs lme4 — and the only CMake available for
nloptr was built against a newer GCCcore than 4.4.2 uses, so lme4 compiled
and then failed at load with `undefined symbol: __cxa_call_terminate`.

**Can it move a result?** For the differential-abundance reproduction,
possibly. DESeq2 1.50.2 is several releases past whatever 4.2.2 carried in
2022, and dispersion estimation and independent filtering have both been
revised across that span. This is the same kind of difference as §2 and is
accepted on the same grounds: reproducing a 2022 software stack exactly is
not practical here, and agreement across software generations is a stronger
result than agreement within one.

Report the versions above in any methods section. They are recorded in
`logs/04_r_packages.txt` as installed, not as intended.
