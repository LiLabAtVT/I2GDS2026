#!/usr/bin/env python3
# =============================================================================
# 45b_summarise_domains.py
# =============================================================================
#
# PURPOSE
#   Turn hmmscan output into an answer to one specific question: do the 14
#   tandem F-box genes retain the F-box domain while lacking LRR and WD40, as
#   Yamagishi et al. 2020 report and build their mechanism on?
#
# WHY A SEPARATE SCRIPT
#   The scanning is one command; the interpretation is where the care is needed.
#   A negative domain call is only as good as its threshold and its controls,
#   and both belong in readable code rather than in an awk one-liner.
#
# METHOD
#   hmmscan is run permissively (-E 1) by 45_domain_scan.sh, so sub-threshold
#   hits survive into the output. This script applies a STATED threshold
#   (default E < 1e-5) and reports, for each protein and each domain of
#   interest: the best E-value, and whether it passed. A domain that missed at
#   E = 3e-4 is a different fact from one with no hit at all, and the paper's
#   argument depends on which it is.
#
# CONTROLS
#   The five proteins the same paper reports as LRR-containing AND F-box-
#   bearing are the internal positive control. If LRR is not detected in ALL
#   five, the method cannot be trusted to detect LRR, and every negative call
#   in the run is void. That is treated as a hard failure (exit 2), not a
#   warning.
#
# INPUTS   --domtbl, --proteins, --cluster, --crosswalk
# OUTPUTS  domain_calls.tsv, cluster_architecture.tsv, printed summary
# =============================================================================
from __future__ import annotations

import argparse
import csv
import sys
from collections import defaultdict
from pathlib import Path

DOMAINS = {
    "PF00646": "F-box",
    "PF12937": "F-box-like",
    "PF00560": "LRR_1",
    "PF13855": "LRR_8",
    "PF00400": "WD40",
    "PF12796": "Ank_2",
}
LRR_ACCS = {"PF00560", "PF13855"}
FBOX_ACCS = {"PF00646", "PF12937"}

# As written in the publication. Translated to INSDC via the crosswalk.
PAPER_LRR_FBOX_CONTROLS = ["NCS13_1_0558", "NCS13_1_0920", "NCS13_1_0921",
                           "NCS13_1_1815", "NCS13_1_1964"]


def parse_domtbl(path: Path):
    """best E-value per (protein, pfam accession)"""
    best: dict[tuple[str, str], float] = {}
    with path.open() as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.split()
            if len(f) < 13:
                continue
            acc = f[1].split(".")[0]
            query, ev = f[3], float(f[6])
            k = (query, acc)
            if k not in best or ev < best[k]:
                best[k] = ev
    return best


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--domtbl", type=Path, required=True)
    ap.add_argument("--proteins", type=Path, required=True)
    ap.add_argument("--cluster", type=Path, required=True)
    ap.add_argument("--crosswalk", type=Path, required=True)
    ap.add_argument("--evalue", type=float, default=1e-5,
                    help="reporting threshold; stated in the output")
    ap.add_argument("--outdir", type=Path, required=True)
    args = ap.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    best = parse_domtbl(args.domtbl)
    proteins = [l[1:].split()[0] for l in args.proteins.read_text().splitlines()
                if l.startswith(">")]

    paper_to_insdc = {}
    with args.crosswalk.open(newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            paper_to_insdc[r["migap_id"].split(".")[0]] = r["insdc_locus_tag"]

    cluster_rows = []
    if args.cluster.exists():
        lines = [l for l in args.cluster.read_text().splitlines() if not l.startswith("#")]
        cluster_rows = list(csv.DictReader(lines, delimiter="\t"))
    in_cluster = {r["insdc_locus_tag"]: r for r in cluster_rows
                  if r.get("in_paper_cluster") == "TRUE"}
    controls = {paper_to_insdc.get(p, p): p for p in PAPER_LRR_FBOX_CONTROLS}

    # --- every protein x every domain of interest ----------------------------
    calls = args.outdir / "domain_calls.tsv"
    with calls.open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["locus_tag", "pfam_accession", "domain", "best_evalue",
                    "passes_threshold", "threshold"])
        for p in proteins:
            for acc, name in DOMAINS.items():
                ev = best.get((p, acc))
                w.writerow([p, acc, name,
                            f"{ev:.3g}" if ev is not None else "no_hit",
                            "yes" if (ev is not None and ev < args.evalue) else "no",
                            args.evalue])

    def has(p, accs):
        return any((best.get((p, a)) is not None and best[(p, a)] < args.evalue) for a in accs)

    def best_of(p, accs):
        vals = [best[(p, a)] for a in accs if (p, a) in best]
        return min(vals) if vals else None

    # --- controls first: they decide whether anything else means anything ----
    out = []
    out.append(f"Reporting threshold: E < {args.evalue:g}")
    out.append("")
    out.append("POSITIVE CONTROLS -- proteins the same paper reports as LRR-bearing:")
    ctrl_ok = 0
    for insdc, paper in sorted(controls.items(), key=lambda kv: kv[1]):
        lrr = best_of(insdc, LRR_ACCS)
        fb = best_of(insdc, FBOX_ACCS)
        ok = lrr is not None and lrr < args.evalue
        ctrl_ok += ok
        out.append(f"  paper {paper} = {insdc:<16} "
                   f"LRR {('%.1e' % lrr) if lrr else 'none':>9}  "
                   f"F-box {('%.1e' % fb) if fb else 'none':>9}   "
                   f"{'OK' if ok else 'NOT DETECTED'}")
    out.append("")

    # --- the cluster ---------------------------------------------------------
    arch = args.outdir / "cluster_architecture.tsv"
    with arch.open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["migap_id", "insdc_locus_tag", "length_bp",
                    "fbox_evalue", "lrr_evalue", "wd40_evalue", "ank_evalue",
                    "fbox_present", "lrr_present", "wd40_present"])
        out.append("THE TANDEM CLUSTER -- the paper reports F-box present, LRR/WD40 absent:")
        out.append(f"  {'paper':<16} {'INSDC':<16} {'F-box':>10} {'LRR':>10} {'WD40':>10}   verdict")
        n_fbox = n_lrr = n_wd = 0
        for lt, r in sorted(in_cluster.items()):
            fb, lrr = best_of(lt, FBOX_ACCS), best_of(lt, LRR_ACCS)
            wd, ank = best.get((lt, "PF00400")), best.get((lt, "PF12796"))
            fb_p, lrr_p, wd_p = has(lt, FBOX_ACCS), has(lt, LRR_ACCS), has(lt, {"PF00400"})
            n_fbox += fb_p; n_lrr += lrr_p; n_wd += wd_p
            verdict = ("as reported" if (fb_p and not lrr_p and not wd_p)
                       else "DIFFERS from the paper")
            out.append(f"  {r['migap_id']:<16} {lt:<16} "
                       f"{('%.1e' % fb) if fb else 'none':>10} "
                       f"{('%.1e' % lrr) if lrr else 'none':>10} "
                       f"{('%.1e' % wd) if wd else 'none':>10}   {verdict}")
            w.writerow([r["migap_id"], lt, r.get("length_bp", ""),
                        f"{fb:.3g}" if fb else "no_hit",
                        f"{lrr:.3g}" if lrr else "no_hit",
                        f"{wd:.3g}" if wd else "no_hit",
                        f"{ank:.3g}" if ank else "no_hit",
                        "yes" if fb_p else "no", "yes" if lrr_p else "no",
                        "yes" if wd_p else "no"])
        out.append("")
        out.append(f"  of {len(in_cluster)} cluster proteins: "
                   f"{n_fbox} carry an F-box, {n_lrr} an LRR, {n_wd} a WD40")

    out.append("")
    # ALL controls must be detected, not merely one. The README, REVIEWERS.md
    # and the talk all state five of five; an earlier version failed only at
    # zero of five, so a run detecting LRR in a single control passed. A method
    # that misses LRR in four proteins the paper calls LRR-bearing cannot
    # support a negative LRR call on the cluster.
    if controls and ctrl_ok < len(controls):
        out += ["RESULT: FAILED.", "",
                f"  LRR was detected in only {ctrl_ok}/{len(controls)} positive controls --",
                "  proteins the paper itself reports as LRR-bearing. All of them must",
                "  be detected before a missing LRR in the cluster means anything, so",
                "  every negative call above is void.",
                "  Check the Pfam release and the threshold before interpreting.", ""]
        print("\n".join(out))
        return 2

    out += [f"RESULT: PASSED. {ctrl_ok}/{len(controls)} positive controls detected LRR,",
            "so negative calls on the cluster are interpretable at the stated",
            "threshold. Domain presence is still not function: see",
            "docs/05_assumptions_register.md.", ""]
    print("\n".join(out))
    return 0


if __name__ == "__main__":
    sys.exit(main())
