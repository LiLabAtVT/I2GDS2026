#!/usr/bin/env python3
# =============================================================================
# 25_build_id_crosswalk.py                                      [QC GATE 2]
# =============================================================================
#
# PURPOSE
#   Build a verified, coordinate-derived crosswalk between the two *Neochlamydia*
#   S13 gene-ID namespaces that the literature and the public databases use
#   interchangeably but which are NOT the same:
#
#     (A) MiGAP namespace   NCS13_1_0051.1   -- used in the 2020 paper's text,
#                                               figures and tables, and in its
#                                               PDF annotation supplement
#     (B) INSDC namespace   NCS13_1_0050     -- the /locus_tag in the deposited
#                                               records AP017977.1 / AP017978.1
#
# BIOLOGICAL RATIONALE / WHY THIS IS A GATE, NOT A CONVENIENCE
#   On chromosome 1 these numbering systems are offset by one. The offset arises
#   because MiGAP, working on a linear representation, emits the CDS that spans
#   the circular origin as TWO features -- one at the start of the molecule and
#   one at the end -- while the INSDC submission represents it as a single joined
#   feature. That extra feature near the origin shifts every subsequent MiGAP
#   number up by one.
#
#   The practical consequence is severe and silent. The 2020 paper's central
#   horizontal-transfer candidate is "NCS13_1_0051". Pulled straight from the
#   deposited proteome, NCS13_1_0051 is a real gene, annotated "F-box only
#   protein 11" -- entirely plausible, correct family, and the WRONG GENE. The
#   paper means the gene deposited as NCS13_1_0050.
#
#   Nothing downstream may use a gene identifier that has not passed through this
#   crosswalk.
#
# METHOD
#   The mapping is derived FROM COORDINATES, never from an assumed arithmetic
#   offset. Features are matched on (replicon, start, end, strand); the
#   origin-spanning CDS is matched by recognising that its MiGAP fragments
#   together reproduce the INSDC joined interval. The observed offset pattern is
#   then REPORTED as a result of the join, so that if a future revision of either
#   source changes the pattern, the change is visible rather than absorbed.
#
#   Do not "simplify" this by subtracting 1. The offset is an empirical finding
#   about two specific files, it differs between the two replicons, and hard-
#   coding it would convert a checkable fact into an unverifiable assumption.
#
# EXPECTED RESULT (established 2026-11-12, recorded as an acceptance test)
#   chr1 / AP017977.1
#     MiGAP 0002..2003  ->  INSDC 0001..2002          (offset -1)
#     MiGAP 0001 (1..1537) + MiGAP 2003 (2586588..2586667)
#                       ->  INSDC NCS13_1_2002 = join(2586588..2586667,1..1537)
#     MiGAP CDS 2003  vs  INSDC CDS 2002   (difference of exactly one, explained)
#   chr2 / AP017978.1
#     MiGAP 0001..0172  ->  INSDC 0001..0172          (offset 0 -- NO shift)
#     The chr2 origin-spanning CDS NCS13_2_0172 is NOT split by MiGAP, which is
#     why chr2 carries no offset. The asymmetry between replicons is the reason
#     a single global offset must never be assumed.
#
#   Worked consequences for the identifiers named in the 2020 paper:
#     HGT candidates   paper 0048 0049 0051 0053 0055 0058
#                   -> INSDC 0047 0048 0050 0052 0054 0057
#     F-box cluster    paper 0045-0058  ->  INSDC 0044-0057  (14 genes, tandem,
#                      all on the minus strand, 68,000-75,783 bp)
#     LRR + F-box      paper 0558 0920 0921 1815 1964
#                   -> INSDC 0557 0919 0920 1814 1963
#     WD40 + F-box     paper 0127 0817 1844 1884
#                   -> INSDC 0126 0816 1843 1883
#     Ankyrin + F-box  paper 0647  ->  INSDC 0646
#
# INPUTS
#   --migap   s13_migap_features.tsv       from 20_extract_pdf_annotation.py
#   --insdc   insdc_features.tsv           from 10_fetch_reference_data.sh
#             Required columns (tab-separated, with header):
#               seqid locus_tag type start end strand is_join product
#             `start`/`end` are the OUTERMOST coordinates of the feature and
#             `is_join` is 1 for a feature whose location uses join().
#   --paper-ids (optional) a file of identifiers quoted from the publication,
#             one per line, which will be translated and written out. Defaults
#             to config/paper_gene_ids.txt if present.
#
# OUTPUTS
#   <outdir>/crosswalk_s13_ids.tsv      THE canonical mapping. Downstream reads this.
#   <outdir>/crosswalk_paper_ids.tsv    The paper's named genes, translated
#   <outdir>/25_crosswalk_report.json   QC metrics
#   <outdir>/25_crosswalk_report.txt    Human-readable version
#
# FAILURE BEHAVIOUR
#   Exit 2 if any CDS on either side fails to map, if a mapping is ambiguous
#   (two features sharing coordinates), or if the recovered offset pattern
#   contradicts the acceptance test above. A partial crosswalk is worse than no
#   crosswalk, because it looks usable.
#
# SOFTWARE / RESOURCES
#   python >= 3.9, standard library only. Single core, < 200 MB, < 5 s.
#
# CITATIONS
#   Yamagishi J et al. J Hum Genet. 2020;65:41-48. doi:10.1038/s10038-019-0684-3
#   INSDC records AP017977.1, AP017978.1 (BioProject PRJDB1385, BioSample SAMD00036751)
#
# =============================================================================

from __future__ import annotations

import argparse
import csv
import json
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

# MiGAP seqid -> INSDC accession. Kept explicit rather than inferred: the
# supplement's seqids contain a misspelling ("NeoClamidia") and a version suffix
# that must not be pattern-matched loosely.
REPLICON_MAP = {
    "NeoClamidia_S13.chr1.v13": "AP017977.1",
    "NeoClamidia_S13.chr2.v13": "AP017978.1",
}

# Acceptance test for the offset pattern, per replicon. Each entry is the offset
# that should be observed for the great majority of CDS on that replicon, plus
# the number of many-to-one (split-feature) relationships expected.
#
# `origin_groups` is the number of INSDC CDS whose location uses join() across
# the circular origin, and `origin_fragments` the number of MiGAP features that
# together stand for them. The two replicons differ: on chr1 MiGAP emits BOTH
# halves of the origin-spanning CDS (hence the downstream numbering shift),
# while on chr2 it emits only the larger fragment (hence no shift). That
# asymmetry is precisely why a single global offset must never be assumed.
EXPECTED_PATTERN = {
    "AP017977.1": {"modal_offset": -1, "origin_groups": 1, "origin_fragments": 2},
    "AP017978.1": {"modal_offset": 0, "origin_groups": 1, "origin_fragments": 1},
}

MIGAP_ID_RE = re.compile(r"^(?P<stem>NCS13_[12]_)(?P<num>\d+)(?:\.\d+)?$")


def read_tsv(path: Path) -> list[dict]:
    with path.open(newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def migap_number(gene_id: str) -> int | None:
    m = MIGAP_ID_RE.match(gene_id)
    return int(m.group("num")) if m else None


def insdc_number(locus_tag: str) -> int | None:
    m = MIGAP_ID_RE.match(locus_tag)
    return int(m.group("num")) if m else None


def build(migap_rows, insdc_rows):
    """
    Match MiGAP features to INSDC features by coordinate.

    Returns (pairs, split_groups, unmatched_migap, unmatched_insdc, ambiguous).
    """
    # Index INSDC CDS by (accession, start, end, strand) and also by the
    # individual segment boundaries of joined features, so that the two MiGAP
    # fragments of an origin-spanning CDS can both find their parent.
    by_exact = {}
    by_boundary = defaultdict(list)
    ambiguous = []

    for r in insdc_rows:
        if r["type"] != "CDS":
            continue
        key = (r["seqid"], int(r["start"]), int(r["end"]), r["strand"])
        if key in by_exact:
            ambiguous.append({"side": "insdc", "key": list(key)})
        by_exact[key] = r
        by_boundary[(r["seqid"], int(r["start"]))].append(r)
        by_boundary[(r["seqid"], int(r["end"]))].append(r)

    pairs = []
    unmatched_migap = []
    split_candidates = defaultdict(list)

    for r in migap_rows:
        if r["type"] != "CDS":
            continue
        acc = REPLICON_MAP.get(r["seqid"])
        if acc is None:
            unmatched_migap.append({**r, "reason": "unknown seqid"})
            continue
        start, end, strand = int(r["start"]), int(r["end"]), r["strand"]
        exact = by_exact.get((acc, start, end, strand))
        if exact is not None:
            pairs.append(
                {
                    "accession": acc,
                    "migap_id": r["gene_ID"],
                    "insdc_locus_tag": exact["locus_tag"],
                    "start": start,
                    "end": end,
                    "strand": strand,
                    "relation": "1:1",
                    "is_one_to_one": True,
                    "insdc_is_join": exact.get("is_join", "0"),
                    "insdc_product": exact.get("product", ""),
                }
            )
            continue

        # Not an exact interval. The expected reason is that this MiGAP feature
        # is one fragment of a CDS that INSDC represents as a join across the
        # circular origin. Such a fragment shares exactly one boundary with the
        # joined parent.
        hits = [
            h
            for h in (by_boundary.get((acc, start), []) + by_boundary.get((acc, end), []))
            if str(h.get("is_join", "0")) == "1"
        ]
        uniq = {h["locus_tag"]: h for h in hits}
        if len(uniq) == 1:
            parent = next(iter(uniq.values()))
            split_candidates[(acc, parent["locus_tag"])].append(r)
        else:
            unmatched_migap.append({**r, "reason": f"no coordinate match ({len(uniq)} join candidates)"})

    split_groups = []
    for (acc, locus_tag), frags in split_candidates.items():
        frag_ids = sorted(f["gene_ID"] for f in frags)
        split_groups.append(
            {
                "accession": acc,
                "insdc_locus_tag": locus_tag,
                "migap_ids": frag_ids,
                "n_fragments": len(frags),
            }
        )
        # Describe the two cases distinctly. On chr1 MiGAP emits both halves of
        # the origin-spanning CDS (n=2), which is what shifts the numbering. On
        # chr2 it emits only the larger half (n=1), so the identifier still
        # corresponds one-to-one even though the interval does not.
        if len(frags) == 1:
            relation = "1:1 partial interval (MiGAP omits the segment across the origin)"
        else:
            relation = f"{len(frags)}:1 (origin-spanning CDS emitted as separate MiGAP features)"
        for f in frags:
            pairs.append(
                {
                    "accession": acc,
                    "migap_id": f["gene_ID"],
                    "insdc_locus_tag": locus_tag,
                    "start": int(f["start"]),
                    "end": int(f["end"]),
                    "strand": f["strand"],
                    "relation": relation,
                    "is_one_to_one": len(frags) == 1,
                    "insdc_is_join": "1",
                    "insdc_product": "",
                }
            )

    matched_tags = {p["insdc_locus_tag"] for p in pairs}
    unmatched_insdc = [
        r for r in insdc_rows if r["type"] == "CDS" and r["locus_tag"] not in matched_tags
    ]
    return pairs, split_groups, unmatched_migap, unmatched_insdc, ambiguous


def offset_profile(pairs):
    """Observed numeric offset (INSDC number - MiGAP number), per replicon."""
    prof = defaultdict(lambda: defaultdict(int))
    for p in pairs:
        if not p.get("is_one_to_one"):
            continue
        a, b = migap_number(p["migap_id"]), insdc_number(p["insdc_locus_tag"])
        if a is None or b is None:
            continue
        prof[p["accession"]][b - a] += 1
    return {acc: dict(d) for acc, d in prof.items()}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--migap", type=Path, required=True)
    ap.add_argument("--insdc", type=Path, required=True)
    ap.add_argument("--paper-ids", type=Path)
    ap.add_argument("--outdir", type=Path, required=True)
    ap.add_argument("--allow-mismatch", action="store_true",
                    help="Diagnostic only. Never use in the workflow.")
    ap.add_argument(
        "--only-accession",
        action="append",
        help="Restrict to one INSDC accession. DIAGNOSTIC ONLY -- used to test a "
             "single replicon when the other is not available locally. The "
             "workflow always runs over both.",
    )
    args = ap.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    migap_rows = read_tsv(args.migap)
    insdc_rows = read_tsv(args.insdc)

    # insdc_features.tsv holds EVERY record 10_fetch_reference_data.sh downloaded
    # -- the comparator genomes as well as S13. This script is about S13 only, so
    # anything else is not an unmatched gene, it is simply out of scope. An
    # earlier version counted all of it as unmatched and failed the gate on
    # 2031 Protochlamydia amoebophila CDS that were never its business.
    #
    # The exclusion is REPORTED rather than silent: a sudden change in what gets
    # excluded means the fetch or the manifest changed, and that is worth seeing.
    s13_accessions = set(REPLICON_MAP.values())
    out_of_scope = Counter(
        r["seqid"] for r in insdc_rows
        if r["seqid"] not in s13_accessions and r["type"] == "CDS"
    )
    insdc_rows = [r for r in insdc_rows if r["seqid"] in s13_accessions]

    if not insdc_rows:
        # sys.exit("message") always exits 1; this script documents 3 for bad
        # input, so write to stderr and exit explicitly.
        print(
            f"ERROR: {args.insdc} contains no features for the S13 replicons "
            f"({', '.join(sorted(s13_accessions))}).\n"
            "       Expected the output of 10_fetch_reference_data.sh. Found only: "
            + (", ".join(sorted(out_of_scope)) or "nothing"),
            file=sys.stderr,
        )
        return 3

    if args.only_accession:
        keep = set(args.only_accession)
        insdc_rows = [r for r in insdc_rows if r["seqid"] in keep]
        migap_rows = [r for r in migap_rows if REPLICON_MAP.get(r["seqid"]) in keep]
        for acc in list(EXPECTED_PATTERN):
            if acc not in keep:
                del EXPECTED_PATTERN[acc]

    pairs, split_groups, unmatched_migap, unmatched_insdc, ambiguous = build(
        migap_rows, insdc_rows
    )
    profile = offset_profile(pairs)

    # --- Acceptance tests ----------------------------------------------------
    failures = []
    if unmatched_migap:
        failures.append(f"{len(unmatched_migap)} MiGAP CDS could not be mapped")
    if unmatched_insdc:
        failures.append(f"{len(unmatched_insdc)} INSDC CDS were never matched")
    if ambiguous:
        failures.append(f"{len(ambiguous)} ambiguous coordinate keys")

    for acc, expect in EXPECTED_PATTERN.items():
        observed = profile.get(acc, {})
        if not observed:
            failures.append(f"{acc}: no 1:1 pairs at all")
            continue
        modal = max(observed, key=observed.get)
        if modal != expect["modal_offset"]:
            failures.append(
                f"{acc}: modal offset is {modal:+d}, acceptance test expects "
                f"{expect['modal_offset']:+d}. The source files have changed; "
                f"re-derive the expectation before proceeding."
            )
        if len(observed) > 1:
            minority = {k: v for k, v in observed.items() if k != modal}
            failures.append(
                f"{acc}: offset is not uniform among 1:1 pairs "
                f"(modal {modal:+d}, also saw {minority}). A non-uniform offset "
                f"means the numbering diverges somewhere in the middle of the "
                f"replicon and cannot be described by a single rule."
            )
        groups = [g for g in split_groups if g["accession"] == acc]
        n_groups = len(groups)
        n_frags = sum(g["n_fragments"] for g in groups)
        if n_groups != expect["origin_groups"]:
            failures.append(
                f"{acc}: {n_groups} origin-spanning group(s), expected "
                f"{expect['origin_groups']}"
            )
        if n_frags != expect["origin_fragments"]:
            failures.append(
                f"{acc}: origin-spanning CDS represented by {n_frags} MiGAP "
                f"feature(s), expected {expect['origin_fragments']}"
            )

    # --- Write the crosswalk -------------------------------------------------
    cw = args.outdir / "crosswalk_s13_ids.tsv"
    with cw.open("w", newline="") as fh:
        w = csv.DictWriter(
            fh,
            delimiter="\t",
            fieldnames=["accession", "migap_id", "insdc_locus_tag", "start", "end",
                        "strand", "relation", "is_one_to_one", "insdc_is_join",
                        "insdc_product"],
        )
        w.writeheader()
        for p in sorted(pairs, key=lambda x: (x["accession"], x["start"])):
            w.writerow(p)

    # --- Translate the identifiers quoted in the publication -----------------
    translated = []
    if args.paper_ids and args.paper_ids.exists():
        lookup = {}
        for p in pairs:
            lookup.setdefault(p["migap_id"].split(".")[0], []).append(p)
        # Parse line by line and strip comments BEFORE tokenising. Splitting the
        # whole file on whitespace would turn every word of every comment into a
        # candidate identifier, which then reports as UNMAPPED and buries the
        # real entries.
        wanted = []
        for line in args.paper_ids.read_text().splitlines():
            line = line.split("#", 1)[0].strip()
            if not line:
                continue
            wanted.extend(line.split())

        unrecognised = [w for w in wanted if not MIGAP_ID_RE.match(w)]
        if unrecognised:
            failures.append(
                f"{len(unrecognised)} entries in {args.paper_ids.name} are not "
                f"well-formed MiGAP identifiers, e.g. {unrecognised[:3]}. A typo "
                f"here would silently drop a gene from the translated table."
            )

        for raw in wanted:
            hits = lookup.get(raw.split(".")[0], [])
            translated.append(
                {
                    "as_written_in_paper": raw,
                    "insdc_locus_tag": ";".join(sorted({h["insdc_locus_tag"] for h in hits})) or "UNMAPPED",
                    "relation": ";".join(sorted({h["relation"] for h in hits})) or "",
                    "product_in_insdc": ";".join(sorted({h["insdc_product"] for h in hits if h["insdc_product"]})),
                }
            )
        # In a full run, a paper-quoted identifier that does not map is a real
        # problem: it means a gene the publication discusses cannot be located
        # in the deposited record. In --only-accession diagnostic mode the other
        # replicon is absent by construction, so this is expected.
        unmapped = [t["as_written_in_paper"] for t in translated
                    if t["insdc_locus_tag"] == "UNMAPPED"]
        if unmapped and not args.only_accession:
            failures.append(
                f"{len(unmapped)} identifier(s) quoted from the publication could "
                f"not be mapped: {unmapped[:5]}"
            )

        pid = args.outdir / "crosswalk_paper_ids.tsv"
        with pid.open("w", newline="") as fh:
            w = csv.DictWriter(
                fh, delimiter="\t",
                fieldnames=["as_written_in_paper", "insdc_locus_tag", "relation", "product_in_insdc"],
            )
            w.writeheader()
            w.writerows(translated)

    report = {
        "script": "25_build_id_crosswalk.py",
        "migap_cds": sum(1 for r in migap_rows if r["type"] == "CDS"),
        "insdc_cds": sum(1 for r in insdc_rows if r["type"] == "CDS"),
        "pairs_written": len(pairs),
        "observed_offset_profile": {k: {str(kk): vv for kk, vv in v.items()} for k, v in profile.items()},
        "split_feature_groups": split_groups,
        "unmatched_migap": unmatched_migap[:20],
        "n_unmatched_migap": len(unmatched_migap),
        "unmatched_insdc": [r["locus_tag"] for r in unmatched_insdc][:20],
        "n_unmatched_insdc": len(unmatched_insdc),
        "insdc_cds_out_of_scope": {k: v for k, v in out_of_scope.items()},
        "ambiguous": ambiguous[:20],
        "acceptance_failures": failures,
        "passed": not failures,
        "paper_ids_translated": translated,
    }
    (args.outdir / "25_crosswalk_report.json").write_text(json.dumps(report, indent=2))

    out = ["=" * 72, "25_build_id_crosswalk.py -- crosswalk report", "=" * 72, ""]
    out.append(f"MiGAP CDS in : {report['migap_cds']}")
    out.append(f"INSDC CDS in : {report['insdc_cds']}")
    out.append(f"Pairs written: {len(pairs)}")
    out.append("")
    if out_of_scope:
        out.append("Out of scope, excluded before matching (not S13):")
        for acc, n in sorted(out_of_scope.items()):
            out.append(f"  {acc}  {n} CDS")
        out.append("")
    out.append("Observed offset (INSDC number - MiGAP number), among 1:1 pairs:")
    for acc, d in profile.items():
        for off, n in sorted(d.items()):
            out.append(f"  {acc}  offset {off:+d}  ->  {n} genes")
    out.append("")
    if split_groups:
        out.append("CDS spanning the circular origin:")
        for g in split_groups:
            word = "feature" if g["n_fragments"] == 1 else "features"
            out.append(
                f"  {g['accession']}  {g['insdc_locus_tag']}  <-  "
                f"{', '.join(g['migap_ids'])}  ({g['n_fragments']} MiGAP {word})"
            )
        out.append("")
    if translated:
        out.append("Identifiers as written in the publication, translated:")
        out.append(f"  {'paper':<18} {'INSDC':<18} product in INSDC")
        for t in translated:
            out.append(
                f"  {t['as_written_in_paper']:<18} {t['insdc_locus_tag']:<18} {t['product_in_insdc'][:40]}"
            )
        out.append("")
    if failures:
        out += ["RESULT: FAILED.", ""] + [f"  - {f}" for f in failures] + [
            "",
            "A partial or contradicted crosswalk must not be used: downstream steps",
            "cannot tell a wrong mapping from a right one.",
            "",
        ]
    else:
        out += [
            "RESULT: PASSED. Every CDS maps, the mapping is unambiguous, and the",
            "offset pattern matches the recorded acceptance test.",
            "",
        ]
    txt = "\n".join(out)
    (args.outdir / "25_crosswalk_report.txt").write_text(txt)
    print(txt)

    return 0 if (not failures or args.allow_mismatch) else 2


if __name__ == "__main__":
    sys.exit(main())
