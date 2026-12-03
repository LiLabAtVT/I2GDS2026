#!/usr/bin/env bash
# =============================================================================
# 30_assembly_qc.sh
# =============================================================================
#
# PURPOSE
#   Compare the complete Neochlamydia S13 assembly against the superseded 2014
#   draft, reproducing what Table 2 of Yamagishi et al. 2020 reports and can
#   actually be recomputed from deposited data.
#
# BIOLOGICAL RATIONALE
#   The 2020 paper's central methodological claim is that long reads removed
#   redundancy the short-read draft had introduced: the draft was 600 kb LARGER
#   than the complete genome and encoded 2832 CDS against 2175, because
#   fragmented assembly duplicated regions into separate contigs. That matters
#   biologically, because the expanded LRR/ankyrin repertoire reported from the
#   draft in 2014 is partly an artefact of counting the same genes more than
#   once. Any gene-family expansion argument built on the draft inherits that
#   inflation.
#
# WHAT IS REPRODUCED AND WHAT IS NOT
#   Reproduced from deposited data: genome size, contig count, N50, GC content,
#   and the draft-vs-complete size difference.
#   NOT reproduced: the published CheckM v1 numbers. CheckM2 is a different
#   tool (see workflow/envs/checkm2.yaml). Its values are reported as a NEW
#   measurement, side by side with the published ones, never merged.
#   Not possible at all: anything needing the raw PacBio/MinION reads.
#
# INPUTS
#   --complete  FASTA of a complete-assembly replicon; repeatable
#               (AP017977.1 chromosome and AP017978.1 plasmid pS13)
#   --draft     FASTA of the 2014 WGS contig set (BASK01)
#   --outdir    where to write
#
# OUTPUTS
#   assembly_qc_summary.tsv      one row per assembly, with a source column
#                                marking each value computed / published / new
#   30_assembly_qc_report.txt    human-readable, including the comparison
#   checkm2/                     CheckM2 output, when the database is available
#
# CHECKM2 DATABASE -- READ THIS
#   CheckM2 needs a ~3 GB DIAMOND database. This script does NOT download it:
#   compute-node network access is checked by module 06 rather than assumed
#   (pitfall 13), and a multi-gigabyte download
#   discovered partway through a job is a bad failure. Fetch it once, on a
#   LOGIN node, then point CHECKM2DB at it:
#
#     conda activate checkm2     # or: module load Miniconda3 && source activate
#     checkm2 database --download --path /projects/<alloc>/checkm2_db
#     export CHECKM2DB=/projects/<alloc>/checkm2_db/CheckM2_database/uniref100.KO.1.dmnd
#
#   Put that export in config/arc.yaml as checkm2_db, or in your shell profile.
#   Without it, this script still runs and still produces every assembly
#   statistic; it reports the CheckM2 section as SKIPPED with this instruction.
#   That is deliberate: a partial result that says which part is missing beats
#   a hard failure that produces nothing.
#
# SOFTWARE   bash, awk, python3 (stdlib). CheckM2 1.0.2 via conda, optional.
# RESOURCES  16 cores / 64 GB / 6 h provisioned in config/arc.yaml. The
#            statistics take seconds; CheckM2 dominates. These numbers are a
#            GUESS until piloted -- see docs/03_arc_guide.md.
# FAILURE    Exits 1 if an input is missing or unreadable. Exits 2 if the
#            computed statistics do not match the acceptance values below.
#            Exits 0 with a SKIPPED note if only the CheckM2 database is absent.
#
# ACCEPTANCE VALUES (checked at the end, every run)
#   complete  2 sequences, 2,817,974 bp, N50 2,586,667, GC 38.0%
#             -- Table 2 of the paper (2,586,667 + 231,307 bp; GC 38.0%).
#   draft     1,342 contigs, 3,187,074 bp, GC 38.0%
#             -- the DEPOSITED BASK01 set, recorded 2026-11-13. Table 2 gives
#             3,206,086 bp / GC 38.2% for the draft; the deposited set is
#             19 kb smaller. That is a known published-vs-deposited
#             discrepancy (docs/05_assumptions_register.md D-10), so the
#             deposited values are what a correct fetch must reproduce.
#
# CITATIONS
#   Yamagishi J et al. J Hum Genet. 2020;65:41-48. Table 2, Figure 2.
#   Ishida K et al. PLoS ONE. 2014;9:e95166. (the draft)
#   Chklovski A et al. Nat Methods. 2023;20:1203-1212. (CheckM2)
# =============================================================================
set -euo pipefail

COMPLETE=(); DRAFT=""; OUTDIR=""
while [[ $# -gt 0 ]]; do
  case "$1" in
    --complete) COMPLETE+=("$2"); shift 2 ;;
    --draft)    DRAFT="$2";       shift 2 ;;
    --outdir)   OUTDIR="$2";      shift 2 ;;
    *) echo "unknown argument: $1" >&2; exit 1 ;;
  esac
done
[[ ${#COMPLETE[@]} -gt 0 && -n "${DRAFT}" && -n "${OUTDIR}" ]] || {
  echo "usage: $0 --complete <fa> [--complete <fa>] --draft <fa> --outdir <dir>" >&2; exit 1; }

mkdir -p "${OUTDIR}"
REPORT="${OUTDIR}/30_assembly_qc_report.txt"
SUMMARY="${OUTDIR}/assembly_qc_summary.tsv"
: > "${REPORT}"
log() { printf '%s\n' "$*" | tee -a "${REPORT}"; }

# Validate inputs as FASTA, not merely as non-empty. A gzip blob carrying a
# .fasta name reaches the statistics step and dies with a UnicodeDecodeError
# about byte 0x8b, which says nothing useful about the actual problem.
for f in "${COMPLETE[@]}" "${DRAFT}"; do
  [[ -s "$f" ]] || { echo "ERROR: missing or empty input: $f" >&2; exit 1; }
  if [[ "$(head -c1 "$f")" != ">" ]]; then
    first2="$(od -An -tx1 -N2 "$f" 2>/dev/null | tr -d ' \n')"
    echo "ERROR: $f does not start with '>' so it is not FASTA." >&2
    echo "       first bytes: ${first2:-empty}" >&2
    [[ "${first2}" == "1f8b" ]] && \
      echo "       This is gzip data. Delete it and re-run 10_fetch_reference_data.sh," >&2 && \
      echo "       which now detects and decompresses it." >&2
    exit 1
  fi
done

log "============================================================"
log "30_assembly_qc.sh"
log "date     : $(date -Is)"
log "complete : ${COMPLETE[*]}"
log "draft    : ${DRAFT}"
log "============================================================"
log ""

# --- assembly statistics ------------------------------------------------------
# Computed here rather than with a dependency: these are four numbers, and a
# tool that needs a module or a conda env is a failure mode we do not need.
stats() {
  # -I is deliberate here and safe: this is an inline, stdlib-only snippet with
  # no third-party imports. Do NOT copy it to scripts that need a module-provided
  # package -- isolated mode ignores PYTHONPATH, which is how EasyBuild modules
  # expose their packages.
  python3 -I -c '
import sys
seqs, name, cur = [], None, []
for path in sys.argv[2:]:
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            if name is not None: seqs.append("".join(cur))
            name, cur = line, []
        elif line:
            cur.append(line)
if name is not None: seqs.append("".join(cur))
lens = sorted((len(s) for s in seqs), reverse=True)
total = sum(lens)
gc = sum(s.upper().count(c) for s in seqs for c in "GC")
acgt = sum(s.upper().count(c) for s in seqs for c in "ACGT")
half, run, n50 = total / 2, 0, 0
for L in lens:
    run += L
    if run >= half: n50 = L; break
print("\t".join([sys.argv[1], str(len(lens)), str(total), str(n50),
                 f"{100.0*gc/acgt:.1f}" if acgt else "NA"]))
' "$@"
}

{
  printf 'assembly\tn_sequences\ttotal_bp\tn50\tgc_percent\tsource\n'
  stats complete "${COMPLETE[@]}" | sed 's/$/\tcomputed/'
  stats draft    "${DRAFT}"       | sed 's/$/\tcomputed/'
} > "${SUMMARY}"

log "Assembly statistics (computed from the deposited sequences):"
column -t -s$'\t' "${SUMMARY}" | sed 's/^/  /' | tee -a "${REPORT}" >/dev/null
column -t -s$'\t' "${SUMMARY}" | sed 's/^/  /'
log ""

C_BP=$(awk -F'\t' '$1=="complete"{print $3}' "${SUMMARY}")
D_BP=$(awk -F'\t' '$1=="draft"{print $3}'    "${SUMMARY}")
log "Draft minus complete: $(( D_BP - C_BP )) bp"
log ""
log "  For comparison -- note that these three numbers disagree:"
log "    600,000 bp   the paper's Discussion ('600 kbp shorter')"
log "    388,112 bp   the paper's OWN Table 2 (3,206,086 - 2,817,974)"
log "                 the text overstates the reduction by about 55%"
log "    the value above, computed from the deposited sequences"
log ""
log "  The qualitative claim holds either way: the draft is substantially"
log "  larger than the finished genome, and the excess is redundant contigs"
log "  rather than sequence missing from the complete assembly. Only the"
log "  figure quoted in the Discussion is wrong."
log "  See docs/05_assumptions_register.md D-08, D-09, D-10."
log ""

# --- published values, quoted as published ------------------------------------
log "Published values (Yamagishi et al. 2020, Table 2) -- NOT recomputed here:"
log "  complete, integrated   2,817,974 bp   2175 CDS   38 tRNA   6 rRNA   GC 38.0%"
log "  chromosome 1 (divided) 2,586,667 bp   2003 CDS   32 tRNA   6 rRNA   GC 38.0%"
log "  chromosome 2 / pS13      231,307 bp    172 CDS    6 tRNA   0 rRNA   GC 37.8%"
log "  2014 draft             3,206,086 bp   2832 CDS   43 tRNA   6 rRNA   GC 38.2%"
log "  CheckM v1: complete 93.5% / 2.0%     draft 93.5% / 18.6%"
log ""

# --- CheckM2, only if its database is present ---------------------------------
log "CheckM2:"
if [[ -z "${CHECKM2DB:-}" ]]; then
  log "  SKIPPED -- CHECKM2DB is not set."
  log "  CheckM2 needs a ~3 GB DIAMOND database. Fetch it once on a LOGIN node:"
  log "    checkm2 database --download --path <somewhere in /projects>"
  log "    export CHECKM2DB=<that path>/CheckM2_database/uniref100.KO.1.dmnd"
  log "  Every assembly statistic above is unaffected."
elif ! command -v checkm2 >/dev/null 2>&1; then
  log "  SKIPPED -- checkm2 not on PATH."
  log "  The rule declares workflow/envs/checkm2.yaml; run through snakemake"
  log "  with --use-conda (scripts/run_workflow.sh does this) rather than"
  log "  invoking this script bare."
else
  BINS="${OUTDIR}/bins"; mkdir -p "${BINS}"
  cat "${COMPLETE[@]}" > "${BINS}/complete.fna"
  cp "${DRAFT}" "${BINS}/draft.fna"
  log "  running checkm2 predict ..."
  checkm2 predict --threads "${SLURM_CPUS_PER_TASK:-4}" \
      --input "${BINS}" --extension .fna \
      --output-directory "${OUTDIR}/checkm2" --force >> "${REPORT}" 2>&1
  Q="${OUTDIR}/checkm2/quality_report.tsv"
  if [[ -s "${Q}" ]]; then
    log "  CheckM2 results:"
    column -t -s$'\t' "${Q}" | sed 's/^/    /' | tee -a "${REPORT}" >/dev/null
    column -t -s$'\t' "${Q}" | sed 's/^/    /'
    awk -F'\t' 'NR>1{print $1"\tNA\tNA\tNA\tNA\tcheckm2_new_measurement\t"$2"\t"$3}' "${Q}" >> "${SUMMARY}"
    log ""
    log "  These are a NEW measurement, not a reproduction of the published"
    log "  CheckM v1 values. Different tool, different model. Agreement would be"
    log "  reassuring; it would not be replication. See assumptions register A-07."
  else
    log "  checkm2 produced no quality_report.tsv -- see ${REPORT}"
  fi
fi
log ""
log "============================================================"
log "Summary table: ${SUMMARY}"
log "============================================================"
log ""

# --- acceptance test -----------------------------------------------------------
# The statistics above were printed beside the published values but never
# compared with them, so a wrong genome could pass with RESULT unstated. Each
# value is now checked; see ACCEPTANCE VALUES in the header for the sources.
ACC_FAIL=0
check_stat() {   # assembly column expected label
  local got
  got="$(awk -F'\t' -v a="$1" -v c="$2" '$1==a && $6=="computed"{print $c}' "${SUMMARY}")"
  if [[ "${got}" == "$3" ]]; then
    log "  OK    $1 $4 = ${got}"
  else
    log "  FAIL  $1 $4 = ${got:-<missing>}, expected $3"
    ACC_FAIL=$((ACC_FAIL + 1))
  fi
}
log "Acceptance test:"
check_stat complete 2 2       "sequences"
check_stat complete 3 2817974 "total_bp   (Table 2)"
check_stat complete 4 2586667 "n50        (Table 2, chr1)"
check_stat complete 5 38.0    "gc_percent (Table 2)"
check_stat draft    2 1342    "contigs    (deposited BASK01; D-09/D-10)"
check_stat draft    3 3187074 "total_bp   (deposited BASK01; Table 2 says 3,206,086, D-10)"
check_stat draft    5 38.0    "gc_percent (deposited BASK01; Table 2 says 38.2)"
log ""
if (( ACC_FAIL > 0 )); then
  log "RESULT: FAILED. ${ACC_FAIL} assembly statistic(s) do not match. The"
  log "fetched sequences are not the ones this pipeline was validated on:"
  log "re-run 10_fetch_reference_data.sh and check its report before going on."
  exit 2
fi
if [[ -s "${OUTDIR}/checkm2/quality_report.tsv" ]]; then
  log "RESULT: PASSED. Every statistic matches; CheckM2 ran as a new measurement."
else
  log "RESULT: PASSED. Every statistic matches; completeness SKIPPED (no CheckM2)."
fi
