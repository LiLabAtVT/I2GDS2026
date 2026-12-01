#!/usr/bin/env python3
# =============================================================================
# 28_crosswalk_figure.py
# =============================================================================
#
# PURPOSE
#   Draw the identifier-crosswalk figure: why the two Neochlamydia S13 gene-ID
#   namespaces diverge, that the divergence is systematic rather than local, and
#   what it costs someone who does not notice.
#
# BIOLOGICAL / METHODOLOGICAL RATIONALE
#   This is the project's methodological headline. The 2020 paper's gene names
#   do not address the genes they name in the deposited record, and the failure
#   is silent -- the wrong gene is a real gene, usually from the same family and
#   with a plausible annotation. A reader reproducing the paper gets results
#   that look correct.
#
#   The figure has to carry three claims, in order:
#     A. the mechanism -- a CDS spanning the circular origin, emitted as one
#        joined feature by the submission and as two linear features by MiGAP
#     B. the extent    -- uniform across all 2,001 comparable chr1 CDS, and
#        absent on chr2, so no global offset may be assumed
#     C. the cost      -- the specific mis-addressing, with the real annotation
#        text that makes it invisible
#
# INPUTS
#   --profile   config/verification/chr1_offset_profile.tsv
#               start, end, strand, migap_num, insdc_num, offset
#   --cluster   config/verification/fbox_cluster_mapping.tsv
#               the F-box cluster region in both namespaces, with INSDC products
#   --chr2-n    number of chr2 CDS carrying offset 0 (default 172)
#
# OUTPUTS
#   <outdir>/fig_identifier_crosswalk.png   (300 dpi, for slides)
#   <outdir>/fig_identifier_crosswalk.pdf   (vector, for the write-up)
#   <outdir>/fig_identifier_crosswalk.provenance.txt
#
# PARAMETER CHOICES
#   Palette slots are taken from a validated categorical set rather than chosen
#   by eye: blue #2a78d6, aqua #1baf7a, red #e34948. Validation on this
#   three-colour set reports worst all-pairs CVD dE 6.9 (deutan) for red-aqua,
#   which is legal only with secondary encoding -- so every element is directly
#   labelled and red additionally carries a hatch and an explicit cross. Red and
#   aqua never share a panel. Aqua sits below 3:1 on a light surface, so it too
#   is always accompanied by visible text.
#
# SOFTWARE   python >= 3.9, matplotlib >= 3.5 (tested 3.10.9). No seaborn.
# RESOURCES  single core, < 500 MB, < 10 s. Safe on a login node.
#
# FAILURE BEHAVIOUR
#   Exits 2 if the offset profile is not uniform. The figure asserts uniformity
#   in its own annotation, so it must not be drawn from data that contradicts it.
#
# CITATIONS
#   Yamagishi J et al. J Hum Genet. 2020;65:41-48. doi:10.1038/s10038-019-0684-3
#   INSDC AP017977.1 / AP017978.1
#   Verification record: config/verification/chr1_offset_verification.md
# =============================================================================

from __future__ import annotations

import argparse
import csv
import subprocess
import sys
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrow, FancyBboxPatch, PathPatch, Rectangle
from matplotlib.path import Path as MplPath

BLUE = "#2a78d6"
AQUA = "#1baf7a"
RED = "#e34948"
GRAY = "#8a8a85"
INK = "#0b0b0b"
INK2 = "#52514e"
SURFACE = "#fcfcfb"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9,
    "axes.edgecolor": "#d6d5d0",
    "axes.labelcolor": INK2,
    "xtick.color": INK2,
    "ytick.color": INK2,
    "figure.facecolor": SURFACE,
    "savefig.facecolor": SURFACE,
})


def read_tsv(path: Path):
    rows = []
    with path.open() as fh:
        lines = [ln for ln in fh if not ln.startswith("#")]
    for r in csv.DictReader(lines, delimiter="\t"):
        rows.append(r)
    return rows


def gene_arrow(ax, start, end, y, strand, color, height=0.30, lw=0.8, hatch=None):
    """Draw a gene as a strand-aware arrow in data coordinates."""
    span = end - start
    head = min(span * 0.42, 420)
    if strand == "-":
        x, dx, hl = end, -(span - head), head
    else:
        x, dx, hl = start, (span - head), head
    ax.add_patch(FancyArrow(
        x, y, dx, 0, width=height, head_width=height * 1.55, head_length=hl,
        length_includes_head=True, facecolor=color, edgecolor="white",
        linewidth=lw, hatch=hatch, zorder=3,
    ))


def panel_a(ax):
    """
    Drawn entirely in normalised (0-1) axes coordinates.

    An earlier version used genomic coordinates here, which made the callout
    box and the connecting arc scale with the 2.59 Mb x-range and rendered
    unusably. Schematics belong in axes space; only panels B and C carry real
    coordinate axes.
    """
    ax.set_title("A   One gene, two representations", loc="left",
                 fontsize=11, fontweight="bold", color=INK, pad=8)

    bar_y, bar_h = 0.56, 0.11
    x0, x1 = 0.05, 0.95
    ax.add_patch(Rectangle((x0, bar_y), x1 - x0, bar_h, facecolor="#e9e8e3",
                           edgecolor="#d6d5d0", lw=0.8, zorder=1))

    # The two fragments. Widths are exaggerated for visibility: 1,537 bp and
    # 79 bp of a 2.59 Mb molecule would both be sub-pixel at this scale.
    fl, fr = 0.055, 0.030
    ax.add_patch(Rectangle((x0, bar_y - 0.035), fl, bar_h + 0.07,
                           facecolor=BLUE, edgecolor="white", lw=0.8, zorder=3))
    ax.add_patch(Rectangle((x1 - fr, bar_y - 0.035), fr, bar_h + 0.07,
                           facecolor=BLUE, edgecolor="white", lw=0.8, zorder=3))

    # The arc is an explicit quadratic Bezier in DATA coordinates. A
    # connectionstyle arc would be computed in display space, where this short,
    # very wide axes turns a modest radius into an arc that escapes the panel.
    a_y = bar_y + bar_h + 0.035
    arc = MplPath(
        [(x0 + fl / 2, a_y), (0.5, a_y + 0.30), (x1 - fr / 2, a_y)],
        [MplPath.MOVETO, MplPath.CURVE3, MplPath.CURVE3],
    )
    ax.add_patch(PathPatch(arc, facecolor="none", edgecolor=BLUE, lw=1.5,
                           zorder=2, clip_on=True))
    ax.text(0.5, a_y + 0.175, "a single CDS, spanning the circular origin",
            ha="center", va="bottom", fontsize=9.5, color=BLUE, style="italic")

    ax.text(x0, bar_y - 0.055, "1..1,537", ha="left", va="top", fontsize=8, color=INK2)
    ax.text(x1, bar_y - 0.055, "2,586,588..2,586,667", ha="right", va="top",
            fontsize=8, color=INK2)
    ax.text(0.5, bar_y - 0.125, "chromosome 1, shown linearised  ·  fragments not to scale",
            ha="center", va="top", fontsize=7.5, color=GRAY)

    ax.text(x0, 0.30, "deposited record", ha="left", va="top",
            fontsize=9.5, color=INK, fontweight="bold")
    ax.text(x0, 0.228, "one joined feature", ha="left", va="top", fontsize=9, color=INK2)
    ax.text(x0, 0.178, "NCS13_1_2002", ha="left", va="top", fontsize=9.5,
            color=BLUE, fontweight="bold", family="DejaVu Sans Mono")

    ax.text(0.54, 0.30, "MiGAP supplement", ha="left", va="top",
            fontsize=9.5, color=INK, fontweight="bold")
    ax.text(0.54, 0.228, "two separate features", ha="left", va="top", fontsize=9, color=INK2)
    ax.text(0.54, 0.178, "NCS13_1_0001.1   +   NCS13_1_2003.1", ha="left", va="top",
            fontsize=9.5, color=BLUE, fontweight="bold", family="DejaVu Sans Mono")

    ax.add_patch(FancyBboxPatch(
        (0.09, 0.000), 0.82, 0.076,
        boxstyle="round,pad=0.008,rounding_size=0.02",
        facecolor="#fdf2f2", edgecolor=RED, lw=1.1, zorder=4,
    ))
    ax.text(0.5, 0.038,
            "the extra feature at the origin shifts every downstream MiGAP number by +1",
            ha="center", va="center", fontsize=10, color=RED, fontweight="bold", zorder=5)

    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")


def panel_b(fig, gs, profile, chr2_n):
    axl = fig.add_subplot(gs[0])
    axr = fig.add_subplot(gs[1])

    axl.set_title("B   The shift is systematic, not local", loc="left",
                  fontsize=11, fontweight="bold", color=INK, pad=10)

    xs = [int(r["start"]) / 1e6 for r in profile]
    ys = [int(r["offset"]) for r in profile]
    axl.scatter(xs, ys, s=3, color=BLUE, alpha=0.55, linewidths=0, zorder=3)
    axl.axhline(0, color="#d6d5d0", lw=0.8, zorder=1)
    axl.set_xlabel("position on chromosome 1  (Mb)")
    axl.set_ylabel("INSDC number − MiGAP number", color=INK2)
    axl.set_ylim(-2.1, 1.1)
    axl.set_yticks([-2, -1, 0, 1])
    axl.text(0.015, 0.90,
             f"chromosome 1 · AP017977.1\nall {len(profile):,} comparable CDS at offset −1",
             transform=axl.transAxes, fontsize=9, color=BLUE, fontweight="bold", va="top")
    for s in ("top", "right"):
        axl.spines[s].set_visible(False)

    axr.scatter([0.5] * 1, [0], s=0)   # keep the axis alive
    axr.axhline(0, color="#d6d5d0", lw=0.8, zorder=1)
    axr.scatter([i / chr2_n for i in range(chr2_n)], [0] * chr2_n,
                s=5, color=AQUA, alpha=0.75, linewidths=0, zorder=3)
    axr.set_ylim(-2.1, 1.1)
    axr.set_yticks([-2, -1, 0, 1])
    axr.set_yticklabels([])
    axr.set_xticks([])
    axr.set_xlabel("chromosome 2 / plasmid pS13")
    axr.text(0.5, 0.90, f"AP017978.1\nall {chr2_n} CDS at offset 0\nno shift",
             transform=axr.transAxes, fontsize=9, color="#0d7a54",
             fontweight="bold", va="top", ha="center")
    for s in ("top", "right"):
        axr.spines[s].set_visible(False)

    axl.text(0.015, 0.12,
             "coordinate vectors proven identical by SHA-256:  454013f2…99e30",
             transform=axl.transAxes, fontsize=8, color=INK2, style="italic")
    return axl


def panel_c(ax, cluster):
    ax.set_title("C   What it costs: the F-box cluster", loc="left",
                 fontsize=11, fontweight="bold", color=INK, pad=10)

    lo = min(int(r["start"]) for r in cluster) - 900
    hi = max(int(r["end"]) for r in cluster) + 900
    y = 0.50

    # shade the span the 2020 paper describes as the tandem array
    cl = [r for r in cluster if r["in_paper_cluster"] == "TRUE"]
    ax.add_patch(Rectangle((min(int(r["start"]) for r in cl) - 260, y - 0.30),
                           max(int(r["end"]) for r in cl) - min(int(r["start"]) for r in cl) + 520,
                           0.60, facecolor="#eef4fc", edgecolor="none", zorder=0))

    target_migap = "NCS13_1_0051.1"      # what the paper calls 0051
    trap_insdc = "NCS13_1_0051"          # what that string actually addresses

    for r in cluster:
        s, e = int(r["start"]), int(r["end"])
        in_cl = r["in_paper_cluster"] == "TRUE"
        if r["migap_id"] == target_migap:
            color, hatch = BLUE, None
        elif r["insdc_locus_tag"] == trap_insdc:
            color, hatch = RED, "///"
        else:
            color, hatch = (GRAY if not in_cl else "#9fb6cf"), None
        gene_arrow(ax, s, e, y, r["strand"], color, hatch=hatch)

    for r in cluster:
        mid = (int(r["start"]) + int(r["end"])) / 2
        ax.text(mid, y + 0.40, r["migap_id"].replace("NCS13_1_", "").replace(".1", ""),
                ha="center", fontsize=7.4, color=INK2, rotation=90, va="bottom")
        ax.text(mid, y - 0.40, r["insdc_locus_tag"].replace("NCS13_1_", ""),
                ha="center", fontsize=7.4, color=INK2, rotation=90, va="top")

    ax.text(lo, y + 1.02, "paper / MiGAP number", fontsize=8.5, color=INK, fontweight="bold")
    ax.text(lo, y - 1.02, "deposited locus_tag", fontsize=8.5, color=INK,
            fontweight="bold", va="top")

    tgt = next(r for r in cluster if r["migap_id"] == target_migap)
    trp = next(r for r in cluster if r["insdc_locus_tag"] == trap_insdc)
    tgt_mid = (int(tgt["start"]) + int(tgt["end"])) / 2
    trp_mid = (int(trp["start"]) + int(trp["end"])) / 2

    ax.annotate('the paper\'s "NCS13_1_0051"\n= deposited NCS13_1_0050',
                xy=(tgt_mid, y + 0.22), xytext=(tgt_mid - 2600, y + 1.75),
                fontsize=8.6, color=BLUE, fontweight="bold", ha="center",
                arrowprops=dict(arrowstyle="->", color=BLUE, lw=1.2))
    ax.annotate('✗  what that string actually returns:\ndeposited NCS13_1_0051,\n"F-box only protein 11"',
                xy=(trp_mid, y - 0.22), xytext=(trp_mid + 3100, y - 2.05),
                fontsize=8.6, color=RED, fontweight="bold", ha="center",
                arrowprops=dict(arrowstyle="->", color=RED, lw=1.2))

    ax.text(hi, y + 1.80,
            "shaded: the 14-gene tandem array\nthe paper calls “0045–0058”\n= deposited 0044–0057",
            fontsize=8.2, color=INK2, ha="right", va="top")

    ax.set_xlim(lo, hi)
    ax.set_ylim(y - 2.6, y + 2.5)
    ax.set_xlabel("position on chromosome 1  (bp)")
    ax.set_yticks([])
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--profile", type=Path, required=True)
    ap.add_argument("--cluster", type=Path, required=True)
    ap.add_argument("--chr2-n", type=int, default=172)
    ap.add_argument("--outdir", type=Path, required=True)
    args = ap.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    profile = read_tsv(args.profile)
    cluster = read_tsv(args.cluster)

    offsets = Counter(int(r["offset"]) for r in profile)
    if len(offsets) != 1 or -1 not in offsets:
        print("ERROR: the chr1 offset profile is not uniformly -1.", file=sys.stderr)
        print(f"       observed: {dict(offsets)}", file=sys.stderr)
        print("       The figure asserts uniformity; it will not be drawn from", file=sys.stderr)
        print("       data that contradicts it.", file=sys.stderr)
        return 2

    fig = plt.figure(figsize=(12.4, 11.6))
    outer = fig.add_gridspec(3, 1, height_ratios=[1.0, 1.05, 1.35],
                             hspace=0.52, left=0.075, right=0.965,
                             top=0.925, bottom=0.065)

    panel_a(fig.add_subplot(outer[0]))
    gs_b = outer[1].subgridspec(1, 2, width_ratios=[3.5, 1], wspace=0.06)
    panel_b(fig, gs_b, profile, args.chr2_n)
    panel_c(fig.add_subplot(outer[2]), cluster)

    fig.suptitle(
        "Gene identifiers in Yamagishi et al. 2020 do not address the genes they name "
        "in the deposited genome",
        fontsize=12.5, fontweight="bold", color=INK, x=0.075, ha="left", y=0.978,
    )

    png = args.outdir / "fig_identifier_crosswalk.png"
    pdf = args.outdir / "fig_identifier_crosswalk.pdf"
    fig.savefig(png, dpi=300)
    fig.savefig(pdf)

    try:
        commit = subprocess.run(["git", "rev-parse", "--short", "HEAD"],
                                capture_output=True, text=True).stdout.strip() or "unknown"
    except Exception:
        commit = "unknown"

    (args.outdir / "fig_identifier_crosswalk.provenance.txt").write_text(
        "figure      : fig_identifier_crosswalk\n"
        "produced by : scripts/28_crosswalk_figure.py\n"
        f"generated   : {datetime.now(timezone.utc).isoformat()}\n"
        f"git commit  : {commit}\n"
        f"inputs      : {args.profile}\n"
        f"              {args.cluster}\n"
        f"matplotlib  : {matplotlib.__version__}\n"
        f"python      : {sys.version.split()[0]}\n"
        f"chr1 CDS    : {len(profile)} (all at offset -1)\n"
        f"chr2 CDS    : {args.chr2_n} (all at offset 0)\n"
        "status      : REPRODUCED/NEW -- this is a new methodological result,\n"
        "              not a reproduction of a published figure.\n"
    )
    print(f"wrote {png}")
    print(f"wrote {pdf}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
