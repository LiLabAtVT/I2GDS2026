#!/usr/bin/env bash
# =============================================================================
# 35_dotplot_draft_vs_complete.sh
# =============================================================================
# PURPOSE
#   Align the superseded 2014 draft (BASK01, 1342 contigs) to the closed 2020
#   assembly and show the correspondence as a dotplot plus summary statistics.
#
# BIOLOGICAL RATIONALE
#   Two assemblies of the same organism exist and the pipeline uses both: the
#   draft for Ishida's candidates, the closed one for everything else. How they
#   relate is therefore load-bearing, and it is currently asserted rather than
#   shown. This module shows it: what fraction of the draft maps, where the
#   draft fragmented, and whether the closed assembly contains sequence the
#   draft lacks.
#
#   It also bears directly on D-10 (the deposited draft is ~19 kb smaller than
#   the published one) and on module 70's finding that the draft's contig
#   numbering cannot be recovered. A contig that maps cleanly is a contig whose
#   identity we can establish by position even though its NAME is lost.
#
# WHAT IT CANNOT DO
#   This is not assembly validation. The raw long reads were never deposited
#   (A-04), so neither assembly can be independently verified. Disagreement
#   between them is reported, never adjudicated.
#
# INPUTS
#   --draft      BASK01 WGS contigs, FASTA
#   --complete   closed assembly FASTA; repeat the flag for each replicon
#   --outdir     destination
#
# OUTPUTS
#   draft_vs_complete.paf      raw minimap2 alignment
#   alignment_summary.tsv      per-contig mapping summary
#   fig_dotplot.png / .pdf     the dotplot
#   35_dotplot_report.txt
#
# FAILURE BEHAVIOUR
#   Exits 1 on missing inputs or absent minimap2.
#   Exits 2 if fewer than half the draft contigs align at all, which would mean
#   the two assemblies are not the same organism and every cross-assembly
#   statement in this pipeline would need revisiting.
#
# SOFTWARE   minimap2, matplotlib (ARC modules, pinned).
# RESOURCES  ~3.2 Mb vs ~3.1 Mb. Minutes, a few GB, 4 cores is ample.
# CITATIONS  Li H. (2018) Bioinformatics 34:3094 (minimap2).
# =============================================================================
set -euo pipefail

DRAFT=""; COMPLETE=(); OUTDIR=""
while [[ $# -gt 0 ]]; do
  case "$1" in
    --draft)    DRAFT="$2"; shift 2 ;;
    --complete) COMPLETE+=("$2"); shift 2 ;;
    --outdir)   OUTDIR="$2"; shift 2 ;;
    *) echo "ERROR: unknown argument: $1" >&2; exit 1 ;;
  esac
done
[[ -s "${DRAFT}" ]] || { echo "ERROR: --draft not found: ${DRAFT}" >&2; exit 1; }
(( ${#COMPLETE[@]} )) || { echo "ERROR: at least one --complete is required" >&2; exit 1; }
[[ -n "${OUTDIR}" ]] || { echo "ERROR: --outdir is required" >&2; exit 1; }
mkdir -p "${OUTDIR}"
REPORT="${OUTDIR}/35_dotplot_report.txt"
: > "${REPORT}"
log() { echo "$*" | tee -a "${REPORT}"; }

command -v minimap2 >/dev/null 2>&1 || {
  echo "ERROR: minimap2 not on PATH. The rule declares it via mload()." >&2; exit 1; }

REF="${OUTDIR}/complete_concat.fasta"
cat "${COMPLETE[@]}" > "${REF}"

log "============================================================"
log "35_dotplot_draft_vs_complete.sh"
log "minimap2 : $(minimap2 --version 2>&1 | head -n1)"
log "============================================================"
log ""

PAF="${OUTDIR}/draft_vs_complete.paf"
# asm10: same species, up to ~10% divergence. These are two assemblies of ONE
# isolate, so asm5 would also serve; asm10 is the tolerant choice so that a
# genuinely divergent region shows up as an alignment to inspect rather than
# as silence.
minimap2 -x asm10 -t "${SLURM_CPUS_PER_TASK:-4}" --secondary=no \
  "${REF}" "${DRAFT}" > "${PAF}" 2>>"${REPORT}"

python3 - "${PAF}" "${DRAFT}" "${OUTDIR}" <<'PY' | tee -a "${REPORT}"
import sys
from collections import defaultdict
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

paf, draft, outdir = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
BLUE, INK2, PALE = "#2a78d6", "#52514e", "#d8d8d4"

lens, name, n = {}, None, 0
for ln in draft.open():
    if ln.startswith(">"):
        if name: lens[name] = n
        name, n = ln[1:].split()[0], 0
    else:
        n += len(ln.strip())
if name: lens[name] = n

best = {}
segs = defaultdict(list)
for ln in paf.open():
    f = ln.rstrip("\n").split("\t")
    if len(f) < 12: continue
    q, qlen, qs, qe, strand, t, tlen, ts, te, nmatch, alen = (
        f[0], int(f[1]), int(f[2]), int(f[3]), f[4], f[5], int(f[6]),
        int(f[7]), int(f[8]), int(f[9]), int(f[10]))
    segs[t].append((ts, te, qs, qe, strand))
    if q not in best or nmatch > best[q][0]:
        best[q] = (nmatch, t, ts, te, strand, qlen, alen)

aligned = len(best)
total = len(lens)
bp_total = sum(lens.values())
bp_aligned = sum(v[6] for v in best.values())

with (outdir / "alignment_summary.tsv").open("w") as fh:
    fh.write("draft_contig\tcontig_len\ttarget\ttarget_start\ttarget_end\tstrand\taln_len\tfrac_contig_aligned\n")
    for q, L in sorted(lens.items(), key=lambda kv: -kv[1]):
        b = best.get(q)
        if b:
            fh.write(f"{q}\t{L}\t{b[1]}\t{b[2]}\t{b[3]}\t{b[4]}\t{b[6]}\t{b[6]/L:.3f}\n")
        else:
            fh.write(f"{q}\t{L}\tUNALIGNED\t\t\t\t0\t0.000\n")

print("")
print(f"  draft contigs                 : {total}")
print(f"  with an alignment             : {aligned}  ({aligned/total:.1%})")
print(f"  draft bp                      : {bp_total:,}")
print(f"  bp in best alignments         : {bp_aligned:,}  ({bp_aligned/bp_total:.1%})")
print("")
print("  An unaligned contig is not necessarily absent from the closed")
print("  assembly: short and repetitive contigs align poorly by construction.")
print("  Disagreement between the two assemblies is reported, never resolved --")
print("  the raw reads were never deposited, so neither can be validated (A-04).")

# --- dotplot ---------------------------------------------------------------
targets = sorted(segs.keys())
if targets:
    fig, axes = plt.subplots(1, len(targets), figsize=(6.2 * len(targets), 6.0),
                             squeeze=False)
    for ax, t in zip(axes[0], targets):
        for ts, te, qs, qe, strand in segs[t]:
            ax.plot([ts, te], [qs, qe] if strand == "+" else [qe, qs],
                    lw=0.8, color=BLUE, alpha=0.75, solid_capstyle="butt")
        ax.set_xlabel(f"{t}  (closed assembly, bp)", fontsize=9, color=INK2)
        ax.set_ylabel("position within draft contig (bp)", fontsize=9, color=INK2)
        ax.set_title(f"{t}   {len(segs[t])} alignment segments",
                     fontsize=10.5, fontweight="bold", loc="left")
        ax.grid(True, lw=0.4, color=PALE)
        for s in ("top", "right"): ax.spines[s].set_visible(False)
    fig.suptitle("2014 draft (BASK01) aligned to the closed assembly — "
                 "each line is one alignment segment",
                 fontsize=12, fontweight="bold", x=0.02, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    # Writes fig_dotplot.png and fig_dotplot.pdf, both declared rule outputs.
    for ext in ("png", "pdf"):
        fig.savefig(outdir / f"fig_dotplot.{ext}", dpi=200, bbox_inches="tight")
    plt.close(fig)
    print(f"  wrote {outdir/'fig_dotplot.png'}")

if aligned < total * 0.5:
    sys.exit("ERROR: fewer than half the draft contigs align. These may not be "
             "the same organism; every cross-assembly statement in this "
             "pipeline would need revisiting before use.")
PY

log ""
log "RESULT: PASSED."
