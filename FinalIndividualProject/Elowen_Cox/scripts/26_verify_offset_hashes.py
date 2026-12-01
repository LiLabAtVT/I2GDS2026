#!/usr/bin/env python3
# =============================================================================
# 26_verify_offset_hashes.py
# =============================================================================
#
# PURPOSE
#   Independently verify that the MiGAP annotation in the 2020 PDF supplement
#   and the deposited INSDC record AP017977.1 describe the SAME set of coding
#   features, by comparing their coordinate vectors cryptographically.
#
# WHY A HASH RATHER THAN A JOIN
#   25_build_id_crosswalk.py already performs the full coordinate join and is
#   the authoritative check. This script answers a narrower question that is
#   useful on its own: are the two annotations describing identical features at
#   all? A digest answers that in two numbers, can be run against either source
#   independently, and can be compared across machines, sessions and years
#   without moving a 2,000-row table around or trusting anyone's transcription
#   of it.
#
#   It is also the check to run first if 25 ever fails: if the digests match,
#   the features are identical and the problem is in the mapping logic; if they
#   differ, a source has changed and the acceptance test must be re-derived.
#
# METHOD
#   1. chromosome-1 CDS features only
#   2. exclude the CDS spanning the circular origin -- one joined feature in
#      the INSDC record, two fragments in the MiGAP output. Both sides then
#      hold 2001 comparable features.
#   3. sort by start coordinate
#   4. "<start>-<end><strand>" per feature, comma-joined, SHA-256
#
#   Equal digests prove element-wise identity of the vectors. Since numbering is
#   strictly sequential by position in both namespaces, that establishes the
#   offset for the whole chromosome rather than for a sample.
#
# EXPECTED VALUES (recorded 2026-11-12; see config/verification/)
#   start-end+strand : 454013f27a208ec715f8eab5782c25c62026861e09b4d8abca7958cb96499e30
#   starts only      : 1e71a44691e758de797bc1b7b2cd419ddede34e7b90e909e09e85ddd8bf99738
#   comparable features : 2001
#
# INPUTS  (exactly one)
#   --migap  s13_migap_features.tsv   from 20_extract_pdf_annotation.py
#   --embl   AP017977.1.embl          from 10_fetch_reference_data.sh, or "-"
#                                     to read an EMBL flat file from stdin
#
# OUTPUT
#   The two digests and the feature count, on stdout. Exit 0 if they match the
#   recorded values, 2 if they do not.
#
# SOFTWARE / RESOURCES
#   python >= 3.9, standard library only. Single core, seconds, trivial memory.
#   Safe to run on a login node.
#
# FAILURE BEHAVIOUR
#   A mismatch is NOT something to override. It means the publisher's supplement
#   or the INSDC record has been revised since the crosswalk's acceptance test
#   was established. Re-derive the expectation deliberately and record the
#   change in docs/05_assumptions_register.md.
#
# =============================================================================

from __future__ import annotations

import argparse
import csv
import hashlib
import re
import sys
from pathlib import Path

EXPECTED = {
    "start_end_strand": "454013f27a208ec715f8eab5782c25c62026861e09b4d8abca7958cb96499e30",
    "starts_only": "1e71a44691e758de797bc1b7b2cd419ddede34e7b90e909e09e85ddd8bf99738",
    "n_features": 2001,
}

# The chr1 origin-spanning CDS. In the INSDC record it is a single joined
# feature; in the MiGAP output it is two fragments starting at these positions.
ORIGIN_FRAGMENT_STARTS = {1, 2586588}


def from_migap(path: Path):
    feats = []
    with path.open(newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["type"] != "CDS" or not r["seqid"].endswith("chr1.v13"):
                continue
            start = int(r["start"])
            if start in ORIGIN_FRAGMENT_STARTS:
                continue
            feats.append((start, int(r["end"]), r["strand"]))
    return feats


def from_embl(text: str):
    feats = []
    for m in re.finditer(r"^FT   CDS\s+(.*(?:\n^FT {19}(?!/).*)*)", text, re.M):
        loc = re.sub(r"\s+", "", m.group(1).replace("FT", ""))
        if "join" in loc:          # the origin-spanning CDS
            continue
        nums = [int(n) for n in re.findall(r"\d+", loc)]
        if not nums:
            continue
        feats.append((min(nums), max(nums), "-" if "complement" in loc else "+"))
    return feats


def digests(feats):
    feats = sorted(feats, key=lambda f: f[0])
    vec = ",".join(f"{s}-{e}{st}" for s, e, st in feats)
    starts = ",".join(str(s) for s, _, _ in feats)
    return (
        hashlib.sha256(vec.encode()).hexdigest(),
        hashlib.sha256(starts.encode()).hexdigest(),
        len(feats),
    )


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--migap", type=Path, help="s13_migap_features.tsv")
    g.add_argument("--embl", help="AP017977.1.embl, or - for stdin")
    args = ap.parse_args()

    if args.migap:
        feats, source = from_migap(args.migap), f"MiGAP supplement ({args.migap.name})"
    else:
        text = sys.stdin.read() if args.embl == "-" else Path(args.embl).read_text(errors="replace")
        feats, source = from_embl(text), "INSDC EMBL record"

    h_full, h_starts, n = digests(feats)

    print(f"source                    : {source}")
    print(f"comparable chr1 CDS       : {n}")
    print(f"sha256(start-end+strand)  : {h_full}")
    print(f"sha256(starts only)       : {h_starts}")
    print()

    problems = []
    if n != EXPECTED["n_features"]:
        problems.append(f"feature count {n}, expected {EXPECTED['n_features']}")
    if h_full != EXPECTED["start_end_strand"]:
        problems.append("start-end+strand digest does not match the recorded value")
    if h_starts != EXPECTED["starts_only"]:
        problems.append("starts-only digest does not match the recorded value")

    if problems:
        print("RESULT: MISMATCH")
        for p in problems:
            print(f"  - {p}")
        print()
        print("A source has changed since this expectation was recorded. Do not")
        print("override it: re-derive the crosswalk acceptance test deliberately")
        print("and note the change in docs/05_assumptions_register.md.")
        return 2

    print("RESULT: MATCHES the recorded verification.")
    print("The MiGAP supplement and the deposited record describe an identical")
    print("set of chr1 coding features; only their numbering differs.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
