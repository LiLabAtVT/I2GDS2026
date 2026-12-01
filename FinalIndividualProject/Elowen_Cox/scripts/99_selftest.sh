#!/usr/bin/env bash
# =============================================================================
# 99_selftest.sh
# =============================================================================
#
# PURPOSE
#   Run every module in this repository against the real data, collecting
#   failures
#   instead of stopping at the first one, and print a single consolidated
#   report.
#
# WHY
#   Snakemake stops at the first failed rule, which is correct for a production
#   run and wasteful during development: a module with four bugs costs four
#   full cycles of push, pull, run, read. This runs each module independently
#   into a sandbox, lets each one fail on its own, and reports everything at
#   once -- so one cycle finds N bugs rather than one.
#
#   It is a DEVELOPMENT tool. It is not a substitute for the workflow: it does
#   not respect the DAG, does not submit to Slurm, and does not write to the
#   real results directory. Use `run_workflow.sh` for anything real.
#
# WHERE IT RUNS
#   A login node is fine -- these are the cheap modules. The expensive ones
#   (50, 55, 60) are deliberately excluded; they belong in Slurm jobs with
#   piloted resources, not in a smoke test.
#
# WHAT IT CHECKS
#   For each module: does it run to completion, does it exit as expected, and
#   does it produce the outputs it claims? A module that exits 0 having written
#   nothing is reported as a failure, because that is the shape of the bug that
#   cost us a cycle in module 45.
#
# INPUTS   the real fetched data under <scratch>/resources, and the real
#          manual inputs under resources/manual_inputs
# OUTPUT   <scratch>/selftest/  plus a summary on stdout
# EXIT     0 if every module passed, 1 otherwise
# =============================================================================
set -uo pipefail          # deliberately NOT -e: collecting failures is the point

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "${ROOT}"

cfg() { sed -n "s/^$1:[[:space:]]*//p" config/arc.yaml | head -n1 | sed 's/[[:space:]]*#.*$//'; }
SCRATCH="$(cfg scratch_dir)"
[[ -n "${SCRATCH}" && -d "${SCRATCH}" ]] || { echo "ERROR: scratch_dir not usable: ${SCRATCH}" >&2; exit 1; }

RES="${SCRATCH}/resources"
SB="${SCRATCH}/selftest"
rm -rf "${SB}" 2>/dev/null || true
mkdir -p "${SB}"

PASS=(); FAIL=(); SKIP=()

# NOTE ON `python3` vs `python3 -I`
#   Do not add -I here. Isolated mode implies -E, which makes Python ignore
#   PYTHONPATH -- and EasyBuild modules provide their packages THROUGH
#   PYTHONPATH. `module load matplotlib` followed by `python3 -I` therefore
#   loads the module successfully and then refuses to look at it, failing with
#   ModuleNotFoundError for a package that is demonstrably present.
#   -I is a sensible precaution when running an interpreter next to files of
#   unknown provenance. These are this repository's own scripts.

# run <name> <expected_exit> <output_that_must_exist> -- <command...>
run() {
  local name="$1" want="$2" must="$3"; shift 3; [[ "$1" == "--" ]] && shift
  printf '  %-28s ' "${name}"
  # Slug the filename: display names contain spaces, and a path with a space in
  # it has to be quoted everywhere downstream or it silently splits.
  local slug="${name// /_}"
  local out="${SB}/${slug}.out"
  "$@" > "${out}" 2>&1
  local got=$?
  if [[ "${got}" != "${want}" ]]; then
    echo "FAIL (exit ${got}, expected ${want})"
    FAIL+=("${name}: exit ${got} != ${want}  [${out}]")
    return
  fi
  if [[ -n "${must}" && ! -s "${must}" ]]; then
    echo "FAIL (exit ok, but no output at $(basename "${must}"))"
    FAIL+=("${name}: exited ${got} but produced no ${must}  [${out}]")
    return
  fi
  echo "ok"
  PASS+=("${name}")
}

need() {  # need <file> <module-name>; records a skip when an input is absent
  if [[ ! -s "$1" ]]; then
    printf '  %-28s %s\n' "$2" "SKIP (missing $(basename "$1"))"
    SKIP+=("$2: missing $1")
    return 1
  fi
  return 0
}

echo "============================================================"
echo "99_selftest.sh"
echo "date    : $(date -Is)"
echo "scratch : ${SCRATCH}"
echo "sandbox : ${SB}"
echo "============================================================"
echo
# Static output-contract check first: it needs no data and no cluster, and it
# catches a declared output that no script ever writes -- the fault that has
# now broken this pipeline three separate times.
run "07 output contracts" 0 "" -- python3 scripts/07_check_output_contracts.py

echo "Modules:"

PDF="resources/manual_inputs/10038_2019_684_MOESM1_ESM.pdf"
if need "${PDF}" "20 extract_annotation"; then
  run "20 extract_annotation" 0 "${SB}/20/s13_migap_features.tsv" -- \
      python3 scripts/20_extract_pdf_annotation.py --pdf "${PDF}" --outdir "${SB}/20"
fi

if [[ -s "${SB}/20/s13_migap_features.tsv" ]]; then
  run "26 verify_offset_hashes" 0 "" -- \
      python3 scripts/26_verify_offset_hashes.py --migap "${SB}/20/s13_migap_features.tsv"
fi

INSDC="${RES}/annotations/insdc_features.tsv"
if need "${INSDC}" "25 build_crosswalk" && [[ -s "${SB}/20/s13_migap_features.tsv" ]]; then
  run "25 build_crosswalk" 0 "${SB}/25/crosswalk_s13_ids.tsv" -- \
      python3 scripts/25_build_id_crosswalk.py \
        --migap "${SB}/20/s13_migap_features.tsv" --insdc "${INSDC}" \
        --paper-ids config/paper_gene_ids.txt --outdir "${SB}/25"

  # Negative control: the gate must REJECT a corrupted coordinate table.
  sed '3s/[0-9][0-9]*/999999999/' "${INSDC}" > "${SB}/insdc_corrupt.tsv"
  run "25 negative control" 2 "" -- \
      python3 scripts/25_build_id_crosswalk.py \
        --migap "${SB}/20/s13_migap_features.tsv" --insdc "${SB}/insdc_corrupt.tsv" \
        --outdir "${SB}/25neg"
fi

CHR="${RES}/genomes/AP017977.1.fasta"; PLS="${RES}/genomes/AP017978.1.fasta"
DRAFT="${RES}/genomes/BASK01_wgs.fasta"
if need "${CHR}" "30 assembly_qc" && need "${DRAFT}" "30 assembly_qc"; then
  run "30 assembly_qc" 0 "${SB}/30/assembly_qc_summary.tsv" -- \
      bash scripts/30_assembly_qc.sh --complete "${CHR}" --complete "${PLS}" \
        --draft "${DRAFT}" --outdir "${SB}/30"
fi

if [[ -s "${SB}/25/crosswalk_s13_ids.tsv" ]]; then
  run "40 extract_proteomes" 0 "${SB}/40/panel_proteins.faa" -- \
      python3 scripts/40_extract_proteomes.py \
        --embl-dir "${RES}/annotations" --crosswalk "${SB}/25/crosswalk_s13_ids.tsv" \
        --outdir "${SB}/40"
fi

if [[ -s "${SB}/40/panel_proteins.faa" ]]; then
  PFAM="$(sed -n 's/^[[:space:]]*pfam_a:[[:space:]]*//p' config/arc.yaml | head -n1 | tr -d '"')"
  PF_ARG=()
  [[ -n "${PFAM}" && "${PFAM}" != REQUIRED_USER_SETTING* && -s "${PFAM}" ]] && PF_ARG=(--pfam "${PFAM}")
  run "45 domain_scan" 0 "${SB}/45/domain_calls.tsv" -- \
      bash scripts/45_domain_scan.sh --proteins "${SB}/40/panel_proteins.faa" \
        --crosswalk "${SB}/25/crosswalk_s13_ids.tsv" \
        --cluster config/verification/fbox_cluster_mapping.tsv \
        "${PF_ARG[@]}" --outdir "${SB}/45"

  # Every output the rule DECLARES must exist after the rule runs, including
  # on the skip path. Module 65's DAG failure came from an output that was
  # produced but undeclared; this catches the mirror case, declared but not
  # produced, which is the one Snakemake reports as a rule failure.
  for f in domain_calls.tsv cluster_architecture.tsv; do
    if [[ ! -s "${SB}/45/${f}" ]]; then
      FAIL+=("45 declared output missing: ${f}")
      echo "  FAIL  45 declared output missing: ${f}"
    fi
  done
fi

# Module 28 is the only script here with a third-party dependency. On a laptop
# matplotlib is just there; on ARC it is a module, and a bare python3 has no
# idea. Load it the same way the workflow does.
if ! command -v module >/dev/null 2>&1; then
  for init in /etc/profile.d/lmod.sh /etc/profile.d/modules.sh \
              /usr/share/lmod/lmod/init/bash /opt/apps/lmod/lmod/init/bash; do
    # shellcheck disable=SC1090
    [[ -r "${init}" ]] && source "${init}" && break
  done
fi
if command -v module >/dev/null 2>&1; then
  MPL="$(sed -n 's/^matplotlib:[[:space:]]*//p' config/modules.yaml | head -n1 | sed 's/[[:space:]]*#.*$//')"
  [[ -n "${MPL}" ]] && module load "${MPL}" 2>/dev/null || true
fi

PROFILE="${SB}/28"
run "28 crosswalk_figure" 0 "${PROFILE}/fig_identifier_crosswalk.png" -- \
    python3 scripts/28_crosswalk_figure.py \
      --profile config/verification/chr1_offset_profile.tsv \
      --cluster config/verification/fbox_cluster_mapping.tsv --outdir "${PROFILE}"

# Module 65 reuses module 28's matplotlib module, already loaded above.
run "65 fbox_cluster_figure" 0 "${SB}/65/fig_fbox_cluster_architecture.png" -- \
    python3 scripts/65_fbox_cluster_figure.py \
      --architecture "${SB}/45/cluster_architecture.tsv" \
      --cluster config/verification/fbox_cluster_mapping.tsv --outdir "${SB}/65"

echo
echo "============================================================"
printf 'passed %d   failed %d   skipped %d\n' "${#PASS[@]}" "${#FAIL[@]}" "${#SKIP[@]}"
echo "============================================================"
if ((${#SKIP[@]})); then
  echo; echo "Skipped (input not present -- not a failure):"
  printf '  %s\n' "${SKIP[@]}"
fi
if ((${#FAIL[@]})); then
  echo; echo "FAILURES:"
  printf '  %s\n' "${FAIL[@]}"
  echo
  echo "Each module's full output is in ${SB}/<name>.out"
  echo "Paste the relevant ones rather than the whole log."
  exit 1
fi
echo; echo "All implemented modules behaved as expected."
