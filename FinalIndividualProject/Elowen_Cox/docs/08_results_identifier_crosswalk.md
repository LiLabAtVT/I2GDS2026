> **Scope note.** This document was written for the full *Neochlamydia*–*Legionella* project. This repository holds only the replication arm (modules 10–45 and 65), so some entries below refer to modules that are not present here. Nothing has been edited out: an entry you cannot find in the code is in the full project, not missing from this one.

# Result: the published gene identifiers do not address the deposited genes

*Status: NEW result. This is not a reproduction of anything in the source
papers.*

## Summary

*Neochlamydia* sp. S13 has a complete, publicly deposited genome
(`GCA_000648235.2` = `AP017977.1` + `AP017978.1`) and a complete published gene
annotation. The gene identifiers used throughout Yamagishi et al. 2020 — in the
text, in Figure 4, in Table 3 — come from the MiGAP annotation distributed as a
PDF supplement. **Those identifiers are offset by one from the `locus_tag`
values in the deposited record, on chromosome 1 but not on chromosome 2.**

A reader who takes an identifier from the paper and retrieves it from the public
record gets the wrong gene. The retrieval succeeds, the gene is real, and it is
usually from the same protein family as the one intended.

## What causes it

`NCS13_1_2002` in `AP017977.1` is `join(2586588..2586667,1..1537)` — one CDS
spanning the circular origin. MiGAP, annotating a linearised sequence, emitted
it as **two** features: `NCS13_1_0001.1` at the start of the molecule and
`NCS13_1_2003.1` at the end. That one additional feature near the origin pushes
every subsequent MiGAP number up by one.

Chromosome 2 has an equivalent origin-spanning CDS,
`NCS13_2_0172` = `complement(join(231132..231307,1..127))`, but MiGAP emitted
only the larger fragment there. No extra feature, no shift.

**The two replicons behave differently, which is why a global offset must never
be assumed and why `25_build_id_crosswalk.py` derives the mapping from
coordinates instead.**

## How it was established

Comparing a two-thousand-row table across two sources invites exactly the kind
of transcription error being investigated, so the coordinate vectors were
compared by cryptographic digest.

Chromosome-1 CDS features were taken from both sources; the origin-spanning CDS
was excluded from each (one joined feature on the INSDC side, two fragments on
the MiGAP side), leaving **2,001** comparable features on both. Each vector was
sorted by start coordinate, rendered as `start-end` plus strand, and hashed.

| | MiGAP supplement | deposited `AP017977.1` |
|---|---|---|
| comparable chr1 CDS | 2,001 | 2,001 |
| SHA-256 (`start-end`+strand) | `454013f2…99e30` | `454013f2…99e30` |
| SHA-256 (starts only) | `1e71a446…f9738` | `1e71a446…f9738` |

Both digests matched. Identical vectors mean the i-th CDS by position is the
same feature in both annotations; since numbering is strictly sequential by
position in both namespaces, the offset is established for the **entire**
chromosome rather than for a sampled region. The observed offset distribution
across all 2,001 features is `{−1: 2001}` — uniform, with no exceptions.

Chromosome 2 was checked by full coordinate join against `AP017978.1`:
172 of 172 CDS mapped, offset uniformly 0.

Reproduce with `scripts/26_verify_offset_hashes.py`; the record is
`config/verification/chr1_offset_verification.md`.

## The mapping

```
chr1:  paper / MiGAP  NCS13_1_N   ==   deposited  NCS13_1_(N−1)    for N ≥ 0002
       paper NCS13_1_0001  +  paper NCS13_1_2003  ==  deposited NCS13_1_2002
chr2:  identical numbering; no offset
```

## What it costs

The 2020 paper's six horizontal-transfer candidates, and what the literal
strings retrieve from the deposited proteome:

| Paper says | Paper means | The literal string returns |
|---|---|---|
| `NCS13_1_0048` | `NCS13_1_0047` | hypothetical protein |
| `NCS13_1_0049` | `NCS13_1_0048` | hypothetical protein |
| **`NCS13_1_0051`** | **`NCS13_1_0050`** | **"F-box only protein 11"** |
| `NCS13_1_0053` | `NCS13_1_0052` | hypothetical protein |
| `NCS13_1_0055` | `NCS13_1_0054` | "F-box/LRR-repeat protein 12-like protein" |
| `NCS13_1_0058` | `NCS13_1_0057` | Uncharacterized protein, 2,181 bp, **+ strand** |

`NCS13_1_0051` is the gene the paper BLASTed against thirteen reference genomes
to build Table 3 — the evidence that the F-box family is restricted to
*Neochlamydia*. Retrieved literally from the deposited record it returns a gene
annotated "F-box only protein 11": right family, plausible product, wrong gene.
There is no error message and no obvious signal that anything has gone wrong.

The last row is the one that would eventually be noticed. The paper describes
`0045`–`0058` as a tandem array of fourteen genes. In deposited numbering that
span is not a tandem array: `0058` is a 2,181 bp forward-strand gene sitting
apart from the rest. The paper's cluster is deposited `0044`–`0057` — fourteen
genes, all minus strand, 213–384 bp each, spanning 68,000–75,783 bp. That
structural mismatch is a second, independent confirmation of the offset.

The other identifier classes shift identically:

| Class | Paper | Deposited |
|---|---|---|
| LRR + F-box | 0558, 0920, 0921, 1815, 1964 | 0557, 0919, 0920, 1814, 1963 |
| WD40 + F-box | 0127, 0817, 1844, 1884 | 0126, 0816, 1843, 1883 |
| Ankyrin + F-box | 0647 | 0646 |

## Why this is the methodological point

Three properties make this failure mode worth a talk rather than a footnote.

**It is silent.** Every lookup succeeds. Nothing is missing, malformed, or
flagged. Verification requires noticing that a result is subtly wrong, and the
wrong answer is plausible — same family, sensible annotation.

**It is invisible to the obvious check.** Confirming that `NCS13_1_0051` exists
in the deposited proteome and is an F-box protein *passes*, and passing is the
wrong outcome.

**It is not anyone's mistake.** Both annotations are internally consistent and
correct under their own conventions. The paper's numbering is right for the
linear MiGAP output; the record's numbering is right for a circular molecule.
The failure lives in the assumption that an identifier means the same thing in
both, which is the assumption a reproduction attempt makes by default.

The general lesson is specific: **when a paper's annotation is distributed
separately from the deposited record, the identifier namespaces are a data
integration problem, not a labelling convention.** A reproduction pipeline needs
a verified crosswalk as a gate before any gene-level analysis, and the gate must
be derived from coordinates — the only thing both sources agree on — rather than
from an assumed arithmetic relationship, which here would have been right on one
replicon and wrong on the other.

## Figure

`figures/fig_identifier_crosswalk.{png,pdf}`, produced by
`scripts/28_crosswalk_figure.py`.

- **A** — the mechanism: one CDS spanning the origin, one joined feature in the
  deposited record, two features in the MiGAP output.
- **B** — the extent: all 2,001 comparable chr1 CDS at offset −1, all 172 chr2
  CDS at offset 0, with the digest equality annotated.
- **C** — the cost: the F-box cluster in both namespaces, marking the gene the
  paper means and the gene its identifier actually returns.

## Limits of this result

It concerns identifier correspondence only. It says nothing about whether the
F-box genes do what the 2020 paper hypothesises, nothing about the HGT claim
(see `05_assumptions_register.md` A-08), and nothing about the protective
phenotype. It does not imply any published conclusion is wrong — the original
authors were working in their own namespace throughout, consistently. It means
that *reproducing* their gene-level work from public data requires a step that
is not documented anywhere, and that omitting it fails quietly.
