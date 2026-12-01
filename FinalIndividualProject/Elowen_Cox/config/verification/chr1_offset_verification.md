# Verification record: the chr1 identifier offset

**Date:** 2026-11-12 · **Verified by:** coordinate-vector hash equality against
the deposited record `AP017977.1` (ENA browser API).

## Claim

For *Neochlamydia* sp. S13 chromosome 1, the gene identifiers used in
Yamagishi et al. 2020 and its PDF annotation supplement (MiGAP namespace,
`NCS13_1_NNNN.1`) are offset by one from the `/locus_tag` values in the
deposited INSDC record (`NCS13_1_NNNN`):

```
MiGAP NCS13_1_N  ==  INSDC NCS13_1_(N-1)        for N = 0002 .. 2003
MiGAP NCS13_1_0001  +  MiGAP NCS13_1_2003  ==  INSDC NCS13_1_2002
```

On chromosome 2 (`AP017978.1`) there is **no offset**.

## Why the offset exists

`NCS13_1_2002` in the deposited record is
`join(2586588..2586667,1..1537)` — a CDS spanning the circular origin. MiGAP,
operating on a linear representation, emitted it as **two** features: one at the
start of the molecule (`NCS13_1_0001.1`, 1..1537) and one at the end
(`NCS13_1_2003.1`, 2586588..2586667). That extra feature near the origin shifts
every subsequent MiGAP number up by one.

Chromosome 2 has an equivalent origin-spanning CDS
(`NCS13_2_0172` = `complement(join(231132..231307,1..127))`), but MiGAP emitted
only the larger fragment, so no shift occurred there. **The asymmetry between
the two replicons is why no global offset may be assumed.**

## Method

Comparing a 2,000-row table across two systems invites transcription error, so
the two coordinate vectors were compared by cryptographic digest instead.

1. From both sources take chromosome-1 CDS features only.
2. Exclude the origin-spanning CDS from both sides — one feature on the INSDC
   side (the `join`), two on the MiGAP side (its fragments at 1 and 2,586,588).
   Both sides then hold **2,001** comparable features.
3. Sort by start coordinate.
4. Form `start-end` + strand per feature, join with commas, and take SHA-256.

Identical digests prove the two vectors are element-for-element identical, which
means the i-th CDS by position is the same feature in both annotations.

## Result

| | MiGAP supplement | INSDC `AP017977.1` |
|---|---|---|
| chr1 CDS total | 2003 | 2002 |
| origin-spanning features excluded | 2 | 1 |
| comparable features | **2001** | **2001** |
| SHA-256 (`start-end`+strand) | `454013f2…99e30` | `454013f2…99e30` |
| SHA-256 (starts only) | `1e71a446…f9738` | `1e71a446…f9738` |

Full digests:

```
start-end+strand : 454013f27a208ec715f8eab5782c25c62026861e09b4d8abca7958cb96499e30
starts only      : 1e71a44691e758de797bc1b7b2cd419ddede34e7b90e909e09e85ddd8bf99738
```

Both matched exactly.

Identifiers at the ends of the sorted vector confirm the direction of the shift:

| position | coordinates | MiGAP id | INSDC locus_tag |
|---|---|---|---|
| first | 2,078–3,073 (+) | `NCS13_1_0002.1` | `NCS13_1_0001` |
| second | 3,463–3,648 (−) | `NCS13_1_0003.1` | `NCS13_1_0002` |
| third | 3,608–4,678 (+) | `NCS13_1_0004.1` | `NCS13_1_0003` |
| … | | | |
| last−2 | 2,582,487–2,583,563 (+) | `NCS13_1_2000.1` | `NCS13_1_1999` |
| last−1 | 2,583,536–2,583,757 (+) | `NCS13_1_2001.1` | `NCS13_1_2000` |
| last | 2,584,296–2,586,092 (+) | `NCS13_1_2002.1` | `NCS13_1_2001` |

Numbering is strictly sequential by position in **both** namespaces, so
element-wise identity of the coordinate vectors establishes the offset across
the entire chromosome — not for a sampled subset.

## How to re-check this

```bash
# MiGAP side (from the extracted supplement)
python3 scripts/26_verify_offset_hashes.py \
    --migap results/20_annotation/s13_migap_features.tsv

# INSDC side (needs internet; ARC login node)
curl -s https://www.ebi.ac.uk/ena/browser/api/embl/AP017977.1 \
  | python3 scripts/26_verify_offset_hashes.py --embl -
```

Both invocations print the same two digests if the record is unchanged. A
mismatch means the publisher's supplement or the INSDC record has been revised,
and the crosswalk's acceptance test in `25_build_id_crosswalk.py` must be
re-derived rather than overridden.

## Consequence

Identifiers quoted from the publication do not address the genes they name in
the deposited proteome. The failure is silent: the wrong gene is a real gene,
often from the same family.

| As written in the paper | Actually is | What INSDC calls the paper's literal string |
|---|---|---|
| `NCS13_1_0048` | `NCS13_1_0047` | hypothetical protein |
| `NCS13_1_0049` | `NCS13_1_0048` | hypothetical protein |
| **`NCS13_1_0051`** (the gene BLASTed for Table 3) | **`NCS13_1_0050`** | **"F-box only protein 11"** |
| `NCS13_1_0053` | `NCS13_1_0052` | hypothetical protein |
| `NCS13_1_0055` | `NCS13_1_0054` | "F-box/LRR-repeat protein 12-like protein" |
| `NCS13_1_0058` | `NCS13_1_0057` | Uncharacterized protein (2,181 bp, + strand — not part of the tandem array) |
