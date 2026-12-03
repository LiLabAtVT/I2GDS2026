#!/usr/bin/env bash
# =============================================================================
# run.sh -- one command, whole replication arm, from a fresh clone
# =============================================================================
#
# PURPOSE
#   Take a reviewer from a just-cloned repository to the reproduced results of
#   Yamagishi et al. 2020 without their having to know the module order.
#
#     bash run.sh
#
# WHAT IT DOES, IN ORDER
#   0. PREFLIGHT   every input is checked BEFORE any work starts, and every
#                  failure is collected and reported at once rather than one
#                  per attempt.
#   1. 00_check_environment.sh     cluster, account, paths, software
#   2. 10_fetch_reference_data.sh  genomes and annotations from INSDC
#   3. run_workflow.sh -n          dry run; a failure here stops the script
#   4. run_workflow.sh gates_only  the two correctness gates
#   5. run_workflow.sh replication Table 2, Fig. 2 and Fig. 4
#   6. SUMMARY     the RESULT line of every module report, and where to look
#
# WHY A DRY RUN BEFORE THE REAL ONE
#   A DAG error found in ten seconds is cheaper than the same error found after
#   a fetch and a Pfam scan. Step 3 is not ceremony.
#
# OPTIONS
#   --gates-only    stop after the gates (about a minute of compute)
#   --dry-run       stop after the dry run; runs nothing and writes no results
#   --skip-fetch    skip step 2 if the reference data is already fetched
#   --no-preflight  skip step 0. USE THIS WHEN YOU ARE TRYING TO BREAK SOMETHING:
#                   preflight refuses a missing supplement or an unfilled config
#                   before the modules get a chance to, so with it on you see the
#                   wrapper's complaint instead of the module's own guard. Turn it
#                   off and the failure comes from the module being tested.
#   -h, --help      this text
#
# WHERE TO RUN IT
#   A TinkerCliffs LOGIN node. Steps 1-3 are short and I/O-bound; steps 4 and 5
#   submit Slurm jobs and wait. Do not run it on a compute node interactively.
#
# FAILURE BEHAVIOUR
#   Exits non-zero at the first failing step, naming the step and what to do.
#   Preflight failures are reported together, before anything runs, and nothing
#   is fetched or computed until every one of them is cleared.
#
# RESOURCES / RUNTIME
#   About an hour end to end (measured 2026-12-01: 58 minutes from a fresh
#   clone), about 45 minutes of it the Pfam scan in module 45 as a 16-core
#   Slurm job. The gates themselves take about a minute.
# =============================================================================
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "${ROOT}"

GATES_ONLY=0; DRY_ONLY=0; SKIP_FETCH=0; NO_PREFLIGHT=0
while (($#)); do
  case "$1" in
    --gates-only) GATES_ONLY=1 ;;
    --dry-run)    DRY_ONLY=1 ;;
    --skip-fetch) SKIP_FETCH=1 ;;
    --no-preflight) NO_PREFLIGHT=1 ;;
    -h|--help)    sed -n '2,50p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'; exit 0 ;;
    *) echo "run.sh: unknown option '$1'. Try --help." >&2; exit 2 ;;
  esac
  shift
done

bold()  { printf '\033[1m%s\033[0m\n' "$*"; }
step()  { echo; bold "=============================================================="; \
          bold "$*"; bold "=============================================================="; }

# -----------------------------------------------------------------------------
# 0. PREFLIGHT -- collect every problem, then stop once
# -----------------------------------------------------------------------------
PROBLEMS=()
SUPPLEMENT="resources/manual_inputs/10038_2019_684_MOESM1_ESM.pdf"
CONFIG="config/arc.yaml"

if ((NO_PREFLIGHT)); then
  bold "Preflight SKIPPED by --no-preflight. Failures will come from the modules themselves."
fi

if [[ ! -f "${CONFIG}" ]]; then
  PROBLEMS+=("${CONFIG} does not exist.
      cp config/arc.example.yaml config/arc.yaml
      \$EDITOR config/arc.yaml      # fill in slurm_account, project_dir, scratch_dir")
else
  LEFT=$(grep -cE '^[[:space:]]*[a-z0-9_]+:[[:space:]]*REQUIRED_USER_SETTING[[:space:]]*(#.*)?$' "${CONFIG}" || true)
  if ((LEFT > 0)); then
    PROBLEMS+=("${CONFIG} still has ${LEFT} unreplaced REQUIRED_USER_SETTING value(s).
      grep -n REQUIRED_USER_SETTING ${CONFIG}")
  fi
fi

if [[ ! -s "${SUPPLEMENT}" ]]; then
  PROBLEMS+=("The 2020 annotation supplement is missing:
      ${SUPPLEMENT}
      It is a subscription work, so it is deliberately not in this repository.
      Class members (I2GDS 2026): copy it from the class ARC folder:
        cp \"/projects/intro2gds/I2GDS2026/Team3/Elowen Final Project/10038_2019_684_MOESM1_ESM.pdf\" resources/manual_inputs/
      Anyone else: fetch it from https://doi.org/10.1038/s10038-019-0684-3
      (supplementary annotation) and put it there under exactly that name.
      Module 20 cannot run without it, and every later module depends on it.")
fi

if [[ -f "${CONFIG}" ]]; then
  SCRATCH="$(sed -n 's/^scratch_dir:[[:space:]]*//p' "${CONFIG}" | head -n1 | sed 's/[[:space:]]*#.*$//' | tr -d '"')"
  if [[ -n "${SCRATCH}" && "${SCRATCH}" != REQUIRED_USER_SETTING* ]]; then
    if [[ ! -d "${SCRATCH}" ]]; then
      PROBLEMS+=("scratch_dir does not exist: ${SCRATCH}
      mkdir -p ${SCRATCH}")
    elif [[ ! -w "${SCRATCH}" ]]; then
      PROBLEMS+=("scratch_dir is not writable: ${SCRATCH}")
    fi
  fi
fi

if ((NO_PREFLIGHT)); then
  PROBLEMS=()
fi

if ((${#PROBLEMS[@]})); then
  echo
  bold "PREFLIGHT FAILED -- nothing has been fetched, submitted or written."
  echo
  for p in "${PROBLEMS[@]}"; do echo "  * ${p}"; echo; done
  echo "Clear these and run again. See REVIEWERS.md."
  exit 1
fi
((NO_PREFLIGHT)) || bold "Preflight passed: config filled in, supplement present, scratch writable."

# -----------------------------------------------------------------------------
# 1-5. the pipeline
# -----------------------------------------------------------------------------
step "1/5  Environment check"
# A fresh clone has no Slurm profile yet (it is gitignored), and the environment
# check fails without one. Render it first; it is idempotent. If config/arc.yaml
# is unfilled the render fails quietly and 00_check_environment.sh reports why.
bash scripts/05_render_slurm_profile.sh >/dev/null 2>&1 || true
bash scripts/00_check_environment.sh

if ((SKIP_FETCH)); then
  step "2/5  Reference data   [SKIPPED by --skip-fetch]"
else
  step "2/5  Fetching reference data from INSDC (needs internet; ~15 min)"
  bash scripts/10_fetch_reference_data.sh
fi

step "3/5  Dry run -- resolving the DAG before spending any compute"
bash scripts/run_workflow.sh -n replication

if ((DRY_ONLY)); then
  echo; bold "--dry-run: stopping here. Nothing was computed."; exit 0
fi

step "4/5  Correctness gates (modules 20 and 25)"
bash scripts/run_workflow.sh gates_only

if ((GATES_ONLY)); then
  echo; bold "--gates-only: stopping after the gates."
else
  step "5/5  Replication set (modules 28, 30, 35, 40, 45, 65)"
  bash scripts/run_workflow.sh replication
fi

# -----------------------------------------------------------------------------
# 6. SUMMARY -- every module's own verdict, in one place
# -----------------------------------------------------------------------------
RESULTS="$(sed -n 's/^scratch_dir:[[:space:]]*//p' "${CONFIG}" | head -n1 | sed 's/[[:space:]]*#.*$//' | tr -d '"')/results"
step "Summary"
echo "Results root: ${RESULTS}"
echo
shopt -s nullglob
FOUND=0
for r in "${RESULTS}"/*/[0-9]*_*report*.txt; do
  FOUND=1
  verdict="$(grep -m1 -E '^RESULT:|^[[:space:]]*RESULT:' "${r}" || true)"
  [[ -z "${verdict}" ]] && verdict="(no RESULT line -- read this report yourself)"
  printf '  %-52s %s\n' "$(basename "$(dirname "${r}")")/$(basename "${r}")" "${verdict}"
done
((FOUND)) || echo "  No module reports found under ${RESULTS} -- that itself is a finding."
echo
echo "A report that does not say PASSED should say why in its own text."
echo "If one does not, that is a bug worth reporting back."
echo
bold "Done."
