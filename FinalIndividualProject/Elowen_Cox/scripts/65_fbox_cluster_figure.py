#!/usr/bin/env python3
# =============================================================================
# 65_fbox_cluster_figure.py
# =============================================================================
#
# PURPOSE
#   Render the F-box cluster of Neochlamydia sp. S13 chromosome 1 as domain
#   EVIDENCE rather than as domain annotation, so that the 2020 paper's
#   negative claim can be read off the figure.
#
# BIOLOGICAL RATIONALE
#   The 2020 paper reports 14 tandem genes that retain the F-box domain but
#   lack the LRR and WD40 domains canonical F-box proteins use for substrate
#   recognition, and proposes that these might act as dominant-negative
#   interference with host SCF ubiquitin ligases. That model is labelled
#   speculative by its own authors.
#
#   A NEGATIVE claim carries a specific evidential burden: it is only
#   meaningful if the search was sensitive enough to have found the thing. So
#   module 45 scans at -E 1 rather than at the Pfam gathering threshold, and
#   this figure plots E-value MAGNITUDE rather than a presence/absence tick.
#   An empty LRR column at E <= 1 means something; an empty column at the
#   gathering threshold would not.
#
# WHY THIS IS NOT A SYNTENY FIGURE (deviation from the scaffold)
#   The scaffold named this module 65_synteny_cluster.R. Two changes, both
#   deliberate and both recorded in docs/05_assumptions_register.md:
#     1. Python/matplotlib, not R. Module 28 already established a matplotlib
#        toolchain pinned and verified on ARC. A second plotting stack for one
#        figure doubles the version pins and the failure modes for no gain.
#     2. The content is domain architecture along the cluster, not synteny
#        between genomes. Cross-genome synteny needs the orthology of module
#        50; it is not available yet and is not what the paper's claim rests on.
#
# THE THIRD PANEL
#   The deposited INSDC products for this cluster NAME domains: "F-box/LRR-
#   repeat protein 12-like protein", "Ankyrin repeat containing protein".
#   Those names come from homology transfer at submission, not from a domain
#   scan of these proteins. Panel C puts the deposited name next to the
#   measured evidence for exactly the domains the name asserts. Where they
#   disagree, the figure says so. This is the project's standing rule --
#   presence of a name is not presence of a domain, and presence of a domain
#   is not evidence of function -- made visible.
#
# INPUTS
#   --architecture  results/45_domains/cluster_architecture.tsv  (from 45b)
#   --cluster       config/verification/fbox_cluster_mapping.tsv
#   --outdir        destination directory
#
# OUTPUTS
#   fig_fbox_cluster_architecture.png   (300 dpi)
#   fig_fbox_cluster_architecture.pdf   (vector, for the slide deck)
#   65_cluster_figure_report.txt
#
# FAILURE BEHAVIOUR
#   If module 45 was skipped (no Pfam database), its architecture table carries
#   a "# SKIPPED" marker or is absent. This script then renders a figure that
#   SAYS SO, at the declared output path, and exits 0. It does not emit a blank
#   or absent figure: a missing panel that looks like an empty result is the
#   failure mode this pipeline is built to prevent.
#   Exits 2 if the cluster mapping cannot be read, or if the architecture table
#   is present and parseable but contains none of the mapped cluster genes --
#   that means the inputs have drifted apart and the figure would be a lie.
#
# SOFTWARE   python >= 3.9, matplotlib (ARC module pinned in config/modules.yaml)
# RESOURCES  single core, < 2 GB, seconds.
# CITATIONS  Pfam PF00646 (F-box), PF12937/PF13013 (F-box-like),
#            PF13855/PF00560 (LRR), PF00400 (WD40), PF12796 (Ankyrin).
#            INSDC AP017977.1.
# =============================================================================

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrow, Rectangle

# House palette -- identical to 28_crosswalk_figure.py so the deck is one set.
BLUE = "#2a78d6"
AQUA = "#1baf7a"
RED = "#e34948"
INK = "#0b0b0b"
INK2 = "#52514e"
PALE = "#d8d8d4"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "axes.edgecolor": INK2,
    "axes.labelcolor": INK2,
    "xtick.color": INK2,
    "ytick.color": INK2,
    "savefig.facecolor": "white",
})

DOMAINS = [("fbox_evalue", "F-box"), ("lrr_evalue", "LRR"),
           ("wd40_evalue", "WD40"), ("ank_evalue", "Ankyrin")]

# Domain words that may appear in a deposited product name. Used only to
# detect a NAME, never to assert a domain.
NAME_CLAIMS = {"F-box": ("f-box",), "LRR": ("lrr", "leucine-rich"),
               "WD40": ("wd40", "wd-40"), "Ankyrin": ("ankyrin",)}


def die(msg: str, code: int = 2) -> None:
    sys.stderr.write("ERROR: " + msg.rstrip() + "\n")
    sys.exit(code)


def read_tsv(path: Path) -> tuple[list[dict], bool]:
    """Return (rows, skipped). A '# SKIPPED' marker makes skipped True."""
    if not path.exists():
        return [], True
    text = path.read_text()
    skipped = any(ln.startswith("# SKIPPED") for ln in text.splitlines())
    lines = [ln for ln in text.splitlines() if not ln.startswith("#")]
    if not lines:
        return [], True
    return list(csv.DictReader(lines, delimiter="\t")), skipped


def ev(raw: str | None) -> float | None:
    """E-value as float, or None for 'no_hit'/blank."""
    if not raw or raw in ("no_hit", "none", "NA", ""):
        return None
    try:
        return float(raw)
    except ValueError:
        return None


def shade(e: float | None):
    """Colour by evidence strength. Returns (facecolor, label)."""
    if e is None:
        return "white", "none"
    if e <= 1e-10:
        return BLUE, f"{e:.0e}"
    if e <= 1e-3:
        return "#7fb0e8", f"{e:.0e}"
    return "#cfe0f5", f"{e:.0e}"   # sub-threshold: visible but plainly weak


def skip_figure(outdir: Path, why: str) -> int:
    fig, ax = plt.subplots(figsize=(11, 3.2))
    ax.axis("off")
    ax.text(0.5, 0.70, "Module 65 — figure not produced", ha="center",
            fontsize=14, fontweight="bold", color=INK)
    ax.text(0.5, 0.45, why, ha="center", fontsize=10.5, color=RED, wrap=True)
    ax.text(0.5, 0.18,
            "This placeholder is deliberate. An absent or blank figure would "
            "read as\n'no domains found', which is a different claim entirely.",
            ha="center", fontsize=9, color=INK2, style="italic")
    for ext in ("png", "pdf"):
        fig.savefig(outdir / f"fig_fbox_cluster_architecture.{ext}",
                    dpi=300, bbox_inches="tight")
    plt.close(fig)
    (outdir / "65_cluster_figure_report.txt").write_text(
        "SKIPPED\n" + why + "\n\nRESULT: SKIPPED. A placeholder figure states why.\n")
    print("SKIPPED: " + why)
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--architecture", type=Path, required=True)
    ap.add_argument("--cluster", type=Path, required=True)
    ap.add_argument("--outdir", type=Path, required=True)
    args = ap.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    if not args.cluster.exists():
        die(f"cluster mapping not found: {args.cluster}")
    cmap_rows, _ = read_tsv(args.cluster)
    genes = [r for r in cmap_rows
             if str(r.get("in_paper_cluster", "")).strip().upper() == "TRUE"]
    if not genes:
        die("cluster mapping contains no rows flagged in_paper_cluster=TRUE")
    genes.sort(key=lambda r: int(r["start"]))

    arch_rows, skipped = read_tsv(args.architecture)
    if skipped or not arch_rows:
        return skip_figure(
            args.outdir,
            "Module 45 produced no domain calls (Pfam-A database not "
            "configured), so there is no evidence to plot.")

    arch = {r["insdc_locus_tag"]: r for r in arch_rows
            if r.get("insdc_locus_tag")}
    present = [g for g in genes if g["insdc_locus_tag"] in arch]
    if not present:
        die("architecture table shares no locus tags with the cluster mapping; "
            "inputs have drifted apart and the figure would misrepresent them.")

    rep: list[str] = []

    def say(s: str = "") -> None:
        rep.append(s)
        print(s)

    say("=" * 70)
    say("65_fbox_cluster_figure.py -- F-box cluster, domain evidence")
    say("=" * 70)
    say(f"  cluster genes (in_paper_cluster=TRUE) : {len(genes)}")
    say(f"  with domain evidence available        : {len(present)}")

    # ---------------------------------------------------------------- figure
    fig = plt.figure(figsize=(13.0, 8.9))
    # Explicit placement rather than gridspec: panel A carries an x-axis
    # label and panel B carries column headers above its grid, so the gap each
    # one needs is different. A single hspace cannot satisfy both without
    # leaving dead space under B.
    L, W = 0.185, 0.780
    axes_box = {"A": [L, 0.800, W, 0.110],
                "B": [L, 0.268, W, 0.412],
                "C": [L, 0.040, W, 0.160]}

    # --- Panel A: the cluster along chr1 ---------------------------------
    axA = fig.add_axes(axes_box["A"])
    lo = min(int(r["start"]) for r in cmap_rows)
    hi = max(int(r["end"]) for r in cmap_rows)
    axA.set_xlim(lo - 400, hi + 400)
    axA.set_ylim(-1.05, 0.95)
    axA.axhline(0, color=PALE, lw=2.5, zorder=1)
    for r in cmap_rows:
        s, e = int(r["start"]), int(r["end"])
        inc = str(r.get("in_paper_cluster", "")).strip().upper() == "TRUE"
        rev = r.get("strand", "+") == "-"
        col = BLUE if inc else PALE
        x, dx = (e, -(e - s)) if rev else (s, e - s)
        axA.add_patch(FancyArrow(
            x, 0, dx, 0, width=0.40, length_includes_head=True,
            head_length=min(170, abs(dx) * 0.45), head_width=0.62,
            facecolor=col, edgecolor="white", lw=0.7, zorder=3))
    axA.set_yticks([])
    for sp in ("left", "right", "top"):
        axA.spines[sp].set_visible(False)
    axA.set_xlabel("AP017977.1 coordinate (bp)", fontsize=9, labelpad=2)
    axA.set_title(
        f"A   The tandem cluster: {len(genes)} genes, all on the minus strand, "
        f"{min(int(g['length_bp']) for g in genes)}–"
        f"{max(int(g['length_bp']) for g in genes)} bp",
        loc="left", fontsize=11, fontweight="bold", color=INK, pad=7)
    axA.text(lo - 300, -0.78, "grey = flanking genes, not part of the cluster",
             fontsize=8.5, color=INK2, style="italic")

    # --- Panel B: domain evidence matrix ---------------------------------
    axB = fig.add_axes(axes_box["B"])
    n = len(present)
    axB.set_xlim(-0.5, len(DOMAINS) - 0.5)
    axB.set_ylim(-0.5, n - 0.5)
    axB.invert_yaxis()
    counts = {lab: 0 for _, lab in DOMAINS}
    for i, g in enumerate(present):
        a = arch[g["insdc_locus_tag"]]
        for j, (key, lab) in enumerate(DOMAINS):
            e = ev(a.get(key))
            fc, txt = shade(e)
            if e is not None:
                counts[lab] += 1
            axB.add_patch(Rectangle((j - 0.46, i - 0.46), 0.92, 0.92,
                                    facecolor=fc, edgecolor=PALE, lw=0.9))
            axB.text(j, i, txt, ha="center", va="center", fontsize=7.6,
                     color="white" if (e is not None and e <= 1e-10) else INK2)
    axB.set_xticks(range(len(DOMAINS)))
    axB.set_xticklabels([lab for _, lab in DOMAINS], fontsize=10)
    axB.xaxis.set_ticks_position("top")
    axB.set_yticks(range(n))
    axB.set_yticklabels([f"{g['migap_id']}   {g['insdc_locus_tag']}"
                         for g in present], fontsize=8.2,
                        family="DejaVu Sans Mono")
    for sp in axB.spines.values():
        sp.set_visible(False)
    axB.tick_params(length=0)
    axB.set_title(
        "B   Domain evidence, searched at E ≤ 1 — far below the gathering "
        "threshold, so an empty column is informative",
        loc="left", fontsize=11, fontweight="bold", color=INK, pad=26)

    # --- Panel C: deposited name vs measured evidence ---------------------
    axC = fig.add_axes(axes_box["C"])
    axC.axis("off")
    axC.set_title("C   What the deposited annotation claims, and what the "
                  "domain scan finds",
                  loc="left", fontsize=11, fontweight="bold", color=INK, pad=6)
    named = []
    for g in present:
        prod = (g.get("insdc_product") or "").lower()
        a = arch[g["insdc_locus_tag"]]
        for key, lab in DOMAINS:
            if any(w in prod for w in NAME_CLAIMS[lab]):
                named.append((g, lab, ev(a.get(key))))
    y = 0.82
    if not named:
        axC.text(0.0, y, "No deposited product name in this cluster asserts a "
                 "specific domain.", fontsize=9.5, color=INK2)
    for g, lab, e in named[:5]:
        ok = e is not None and e <= 1e-3
        axC.text(0.0, y, g["insdc_locus_tag"], fontsize=9,
                 family="DejaVu Sans Mono", color=INK)
        axC.text(0.105, y, f'"{g["insdc_product"]}"', fontsize=9,
                 color=INK2, style="italic")
        axC.text(0.60, y, f"name asserts {lab}", fontsize=9, color=INK2)
        axC.text(0.775, y,
                 f"scan: {('supported, E=%.0e' % e) if ok else 'NOT supported'}",
                 fontsize=9, color=(AQUA if ok else RED), fontweight="bold")
        y -= 0.200
    axC.text(0.0, max(y - 0.02, 0.02),
             "A product name is transferred from a homolog at submission; it "
             "is not a domain call on this protein.\nNeither a name nor a "
             "domain is evidence of function. Every row here is a candidate.",
             fontsize=8.5, color=INK2, style="italic", va="top")

    fig.suptitle(
        "Neochlamydia sp. S13 — F-box cluster, chromosome 1 (AP017977.1)",
        x=0.185, ha="left", y=0.975, fontsize=13.5, fontweight="bold", color=INK)

    for ext in ("png", "pdf"):
        fig.savefig(args.outdir / f"fig_fbox_cluster_architecture.{ext}",
                    dpi=300, bbox_inches="tight")
    plt.close(fig)

    say("")
    say("  domain detections across the cluster (E <= 1):")
    for _, lab in DOMAINS:
        say(f"    {lab:<9}: {counts[lab]}/{n}")
    say("")
    as_reported = bool(counts["F-box"] and not counts["LRR"] and not counts["WD40"])
    if as_reported:
        say("  Pattern AS REPORTED by the 2020 paper: F-box retained, LRR and")
        say("  WD40 absent even at a permissive threshold.")
    else:
        say("  Pattern DIFFERS from the 2020 paper. This is a published-method")
        say("  discrepancy and must be recorded in the assumptions register,")
        say("  not reconciled silently.")
    say("")
    say("  Reminder: domain presence is not function. The dominant-negative")
    say("  SCF-interference model is labelled speculative by its own authors,")
    say("  and nothing here tests it.")
    for ext in ("png", "pdf"):
        say(f"  wrote {args.outdir / ('fig_fbox_cluster_architecture.' + ext)}")
    say("")
    # A RESULT line, like every other module, so run.sh's summary can report
    # it. A differing pattern is a scientific finding, not a pipeline error,
    # so it does not exit non-zero -- but it must not read as PASSED either.
    if as_reported:
        say(f"RESULT: PASSED. F-box in {counts['F-box']}/{n}, LRR {counts['LRR']}/{n}, "
            f"WD40 {counts['WD40']}/{n}, matching Fig. 4 of the 2020 paper.")
    else:
        say(f"RESULT: DIFFERS from the 2020 paper (F-box {counts['F-box']}/{n}, "
            f"LRR {counts['LRR']}/{n}, WD40 {counts['WD40']}/{n}). Record it in docs/05.")

    (args.outdir / "65_cluster_figure_report.txt").write_text("\n".join(rep) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
