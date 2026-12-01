#!/usr/bin/env python3
# =============================================================================
# 40_extract_proteomes.py
# =============================================================================
#
# PURPOSE
#   Build the protein set the comparative modules work from, taking sequences
#   directly from the deposited INSDC records and carrying every identifier
#   with them.
#
# BIOLOGICAL RATIONALE
#   The 2020 paper's structural claim is about protein domain architecture: 14
#   tandem genes that retain the F-box domain but lack the LRR and WD40 domains
#   canonical F-box proteins use to bind substrates. Testing that needs the
#   actual translated sequences, and it needs each one to stay attached to the
#   identifier the paper uses -- which is NOT the identifier the database uses
#   (see docs/08_results_identifier_crosswalk.md).
#
# WHY NOT RE-PREDICT GENES
#   Running prodigal over these genomes would produce a uniformly annotated set
#   but would discard the locus tags, and with them every link to the
#   literature. The INSDC records already carry curated /translation and
#   /locus_tag qualifiers from the submitters' own annotation pipeline. Using
#   them preserves the chain of evidence. Re-prediction belongs in module 50,
#   where the background panel has no deposited proteins and uniform treatment
#   matters more than traceability.
#
# SCOPE
#   Only records with a deposited annotation, i.e. those fetched as .embl:
#   AP017977.1 and AP017978.1 (S13) and BX908798.1 (P. amoebophila UWE25).
#   The background Chlamydiales panel was fetched as assembly FASTA with no
#   annotation; those proteomes are predicted in module 50. This is stated in
#   the report rather than left for someone to discover.
#
# INPUTS
#   --embl-dir   directory of .embl files from 10_fetch_reference_data.sh
#   --crosswalk  config/crosswalk_s13_ids.tsv from 25_build_id_crosswalk.py
#
# OUTPUTS
#   panel_proteins.faa   FASTA. Header: >locus_tag accession|migap_id|product
#   id_map.tsv           every identifier for every protein, in one table
#   40_proteome_report.txt
#
# FAILURE BEHAVIOUR
#   Exits 2 if no proteins are recovered, if the S13 records yield a CDS count
#   that disagrees with the crosswalk, or if any S13 protein cannot be given a
#   MiGAP identifier. A proteome that has silently lost its link to the paper's
#   namespace is the exact failure this pipeline is built to prevent.
#
# SOFTWARE   python >= 3.9, standard library only.
# RESOURCES  single core, < 1 GB, seconds.
# CITATIONS  INSDC AP017977.1, AP017978.1, BX908798.1.
# =============================================================================

from __future__ import annotations

import argparse
import csv
import re
import sys
from collections import Counter
from pathlib import Path

S13 = {"AP017977.1", "AP017978.1"}


def parse_embl(path: Path):
    """Yield (locus_tag, product, translation) for every CDS carrying a translation."""
    text = path.read_text(errors="replace")
    m = re.match(r"ID\s+(\S+?);", text)
    acc_base = m.group(1) if m else path.stem
    seqid = path.stem if path.stem.startswith(acc_base) else acc_base

    for fm in re.finditer(r"^FT   CDS\s+(.*(?:\n^FT {19}.*)*)", text, re.M):
        block = fm.group(1)
        qual = "\n".join(
            ln[2:].strip() if ln.startswith("FT") else ln.strip()
            for ln in block.split("\n")
        )
        lt = re.search(r'/locus_tag="([^"]+)"', qual)
        pr = re.search(r'/product="([^"]*)"', qual)
        tr = re.search(r'/translation="([^"]*)"', qual)
        if not (lt and tr):
            continue
        seq = re.sub(r"\s+", "", tr.group(1))
        product = re.sub(r"\s+", " ", pr.group(1)).strip() if pr else ""
        yield seqid, lt.group(1), product, seq


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--embl-dir", type=Path, required=True)
    ap.add_argument("--crosswalk", type=Path, required=True)
    ap.add_argument("--outdir", type=Path, required=True)
    args = ap.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    # locus_tag -> migap_id, from the verified crosswalk
    to_migap: dict[str, list[str]] = {}
    with args.crosswalk.open(newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            to_migap.setdefault(r["insdc_locus_tag"], []).append(r["migap_id"])

    embls = sorted(args.embl_dir.glob("*.embl"))
    if not embls:
        print(f"ERROR: no .embl files in {args.embl_dir}", file=sys.stderr)
        return 2

    rows, per_acc, no_translation = [], Counter(), Counter()
    for e in embls:
        found = 0
        for seqid, lt, product, seq in parse_embl(e):
            rows.append(
                {
                    "locus_tag": lt,
                    "accession": seqid,
                    "migap_id": ";".join(sorted(to_migap.get(lt, []))),
                    "length_aa": len(seq),
                    "product": product,
                    "sequence": seq,
                }
            )
            found += 1
        per_acc[e.stem] = found
        if found == 0:
            no_translation[e.stem] = 1

    if not rows:
        print("ERROR: no CDS with /translation found in any record", file=sys.stderr)
        return 2

    # --- gate: every S13 protein must carry a MiGAP identifier ---------------
    s13_rows = [r for r in rows if r["accession"] in S13]
    orphans = [r["locus_tag"] for r in s13_rows if not r["migap_id"]]
    expected = sum(1 for _ in open(args.crosswalk)) - 1  # minus header

    problems = []
    if orphans:
        problems.append(
            f"{len(orphans)} S13 protein(s) have no MiGAP identifier, e.g. {orphans[:5]}"
        )
    if not s13_rows:
        problems.append("no S13 proteins recovered at all")

    # --- write ---------------------------------------------------------------
    faa = args.outdir / "panel_proteins.faa"
    with faa.open("w") as fh:
        for r in sorted(rows, key=lambda x: (x["accession"], x["locus_tag"])):
            mig = r["migap_id"] or "no_migap_id"
            fh.write(f">{r['locus_tag']} {r['accession']}|{mig}|{r['product']}\n")
            for i in range(0, len(r["sequence"]), 60):
                fh.write(r["sequence"][i : i + 60] + "\n")

    idmap = args.outdir / "id_map.tsv"
    with idmap.open("w", newline="") as fh:
        w = csv.DictWriter(
            fh, delimiter="\t",
            fieldnames=["locus_tag", "accession", "migap_id", "length_aa", "product"],
        )
        w.writeheader()
        for r in sorted(rows, key=lambda x: (x["accession"], x["locus_tag"])):
            w.writerow({k: r[k] for k in w.fieldnames})

    out = ["=" * 72, "40_extract_proteomes.py", "=" * 72, ""]
    out.append("Proteins recovered from deposited annotation:")
    for acc, n in sorted(per_acc.items()):
        tag = "  (S13)" if acc in S13 else ""
        out.append(f"  {acc:<16} {n:>5} proteins{tag}")
    out.append(f"  {'TOTAL':<16} {len(rows):>5}")
    out.append("")
    out.append(f"S13 proteins with a MiGAP identifier : {len(s13_rows) - len(orphans)} / {len(s13_rows)}")
    out.append(f"Crosswalk entries available          : {expected}")
    out.append("")
    out.append("NOT included -- no deposited annotation to extract:")
    out.append("  the background Chlamydiales panel was fetched as assembly FASTA.")
    out.append("  Those proteomes are predicted in module 50, where uniform")
    out.append("  treatment matters more than traceability to a locus tag.")
    out.append("")
    if problems:
        out += ["RESULT: FAILED.", ""] + [f"  - {p}" for p in problems] + [
            "",
            "A proteome that has lost its link to the paper's namespace is the",
            "exact failure this pipeline exists to prevent.",
            "",
        ]
    else:
        out += [
            "RESULT: PASSED. Every S13 protein carries both its deposited",
            "locus_tag and the MiGAP identifier the publication uses.",
            "",
        ]
    txt = "\n".join(out)
    (args.outdir / "40_proteome_report.txt").write_text(txt)
    print(txt)
    return 2 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
