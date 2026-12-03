#!/usr/bin/env bash
# =============================================================================
# 00_check_environment.sh
# =============================================================================
#
# PURPOSE
#   Refuse to let the pipeline start in a state that will waste queue time or,
#   worse, produce output that looks fine and is not. Run this first, every
#   time, on the cluster you intend to use.
#
# WHY THIS EXISTS
#   The expensive failures on a shared cluster are not crashes. They are jobs
#   that sit in the queue for two days and then die on a missing module, jobs
#   that write to a scratch directory on the wrong cluster, and jobs that run
#   under an unset account. All three are detectable in under a minute.
#
# WHAT IT CHECKS
#   1. config/arc.yaml exists and contains no unreplaced REQUIRED_USER_SETTING
#   2. the Slurm account is real and you are associated with it
#   3. the partition and QoS named in the config actually exist
#   4. scratch_dir and project_dir exist and are writable
#   5. files already in scratch are not close to the 90-day deletion age
#   6. every software module the pipeline names can be loaded
#   7. you are not accidentally on a login node about to run something heavy
#
# INPUTS   config/arc.yaml, config/modules.yaml
# OUTPUTS  results/00_environment_report.txt  (and a non-zero exit on failure)
#
# RESOURCES / RUNTIME
#   Login node. Single core, seconds. This is one of only two scripts intended
#   to run on a login node (the other is 10_fetch_reference_data.sh).
#
# FAILURE BEHAVIOUR
#   Exits 1 on any hard failure, after reporting ALL problems rather than
#   stopping at the first -- so that one run tells you everything to fix.
#
# =============================================================================

set -uo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
CONFIG="${REPO_ROOT}/config/arc.yaml"
MODULES="${REPO_ROOT}/config/modules.yaml"
REPORT_DIR="${REPO_ROOT}/results"
REPORT="${REPORT_DIR}/00_environment_report.txt"

mkdir -p "${REPORT_DIR}"
: > "${REPORT}"

FAILURES=0
WARNINGS=0

say()  { printf '%s\n' "$*" | tee -a "${REPORT}"; }
ok()   { say "  [ OK ]   $*"; }
warn() { say "  [WARN]   $*"; WARNINGS=$((WARNINGS + 1)); }
fail() { say "  [FAIL]   $*"; FAILURES=$((FAILURES + 1)); }

# Minimal YAML scalar reader. Deliberately dependency-free: this script must run
# before any environment is set up, so it cannot rely on python yaml or yq.
cfg() {
  local key="$1"
  sed -n "s/^${key}:[[:space:]]*//p" "${CONFIG}" 2>/dev/null \
    | head -n1 \
    | sed 's/[[:space:]]*#.*$//' \
    | sed 's/^"\(.*\)"$/\1/' \
    | sed "s/^'\(.*\)'$/\1/"
}

say "============================================================"
say "00_check_environment.sh"
say "date     : $(date -Is)"
say "host     : $(hostname -f 2>/dev/null || hostname)"
say "user     : ${USER:-unknown}"
say "repo     : ${REPO_ROOT}"
say "============================================================"
say ""

# --- 1. config present and filled in -----------------------------------------
say "[1] Configuration"
if [[ ! -f "${CONFIG}" ]]; then
  fail "config/arc.yaml not found. Copy config/arc.example.yaml to config/arc.yaml and edit it."
  say ""
  say "Cannot continue without a configuration file."
  exit 1
fi
ok "config/arc.yaml found"

# Match a placeholder only where it is a VALUE, not where the string appears in
# a comment and not the *_OR_AUTO variant, which is legitimately optional.
# (An earlier version grepped the whole file for the bare string, so the
# explanatory comments in arc.example.yaml made this check fail every time.)
PLACEHOLDER_RE='^[[:space:]]*[a-z0-9_]+:[[:space:]]*REQUIRED_USER_SETTING[[:space:]]*(#.*)?$'
if grep -qE "${PLACEHOLDER_RE}" "${CONFIG}"; then
  fail "config/arc.yaml still has unreplaced required settings:"
  grep -nE "${PLACEHOLDER_RE}" "${CONFIG}" | sed 's/^/           /' | tee -a "${REPORT}"
  say "           Replace each one. The comments in config/arc.example.yaml give"
  say "           the exact command that finds each value."
else
  ok "all required settings replaced"
fi

OPTIONAL_LEFT=$(grep -cE '^[[:space:]]*[a-z0-9_]+:[[:space:]]*REQUIRED_USER_SETTING_OR_AUTO' "${CONFIG}" || true)
if [[ "${OPTIONAL_LEFT}" -gt 0 ]]; then
  ok "${OPTIONAL_LEFT} optional setting(s) left on auto (fine; the owning script fetches them)"
fi

ACCOUNT="$(cfg slurm_account)"
PARTITION="$(cfg partition)"
QOS="$(cfg qos)"
SCRATCH="$(cfg scratch_dir)"
PROJECT="$(cfg project_dir)"
WARN_AGE="$(cfg scratch_age_warning_days)"
WARN_AGE="${WARN_AGE:-60}"

# Paths containing spaces are a recurring source of silent breakage in shell
# pipelines: one unquoted expansion anywhere and the path splits into two
# arguments, usually producing a confusing 'No such file or directory' for a
# path that plainly exists. Everything in this repo quotes its expansions, but
# third-party tools invoked downstream may not.
for pair in "project_dir:${PROJECT}" "scratch_dir:${SCRATCH}"; do
  name="${pair%%:*}"; path="${pair#*:}"
  case "${path}" in
    *" "*)
      warn "${name} contains spaces: '${path}'"
      warn "  This repo quotes its own expansions, but tools called downstream"
      warn "  (and anyone who later edits a script) may not. Renaming the"
      warn "  directory to remove spaces is the durable fix."
      ;;
  esac
done

say ""

# --- 2. Slurm account ---------------------------------------------------------
say "[2] Slurm account"
if ! command -v sacctmgr >/dev/null 2>&1; then
  warn "sacctmgr not on PATH -- not on a Slurm cluster? Skipping account checks."
  warn "Run this script on a TinkerCliffs login node before submitting anything."
elif [[ -z "${ACCOUNT}" || "${ACCOUNT}" == "REQUIRED_USER_SETTING" ]]; then
  fail "slurm_account is not set in config/arc.yaml"
else
  if sacctmgr -nP show assoc user="${USER}" format=account 2>/dev/null | grep -qx "${ACCOUNT}"; then
    ok "account '${ACCOUNT}' exists and you are associated with it"
  else
    fail "account '${ACCOUNT}' is not among your Slurm associations."
    say  "           Your associations are:"
    sacctmgr -nP show assoc user="${USER}" format=account 2>/dev/null \
      | sort -u | sed 's/^/             /' | tee -a "${REPORT}"
    say  "           If this list is empty, you have no allocation yet. A PI must"
    say  "           create one at https://coldfront.arc.vt.edu and add you to it."
  fi
fi
say ""

# --- 3. partition and QoS -----------------------------------------------------
say "[3] Partition and QoS"
if command -v sinfo >/dev/null 2>&1; then
  if sinfo -h -o '%P' 2>/dev/null | tr -d '*' | grep -qx "${PARTITION}"; then
    ok "partition '${PARTITION}' exists"
  else
    fail "partition '${PARTITION}' not found on this cluster. Available:"
    sinfo -h -o '%P' 2>/dev/null | tr -d '*' | sort -u | sed 's/^/             /' | tee -a "${REPORT}"
  fi
else
  warn "sinfo not available; cannot verify the partition"
fi

if command -v sacctmgr >/dev/null 2>&1 && [[ -n "${QOS}" ]]; then
  if sacctmgr -nP show qos format=name 2>/dev/null | grep -qx "${QOS}"; then
    ok "QoS '${QOS}' exists"
    if [[ "${QOS}" == *_short ]]; then
      warn "'${QOS}' bills at a usage factor of 2. Confirm that is intended."
    fi
  else
    fail "QoS '${QOS}' not found"
  fi
fi
say ""

# --- 4. storage ---------------------------------------------------------------
say "[4] Storage"
for pair in "scratch_dir:${SCRATCH}" "project_dir:${PROJECT}"; do
  name="${pair%%:*}"; path="${pair#*:}"
  if [[ -z "${path}" || "${path}" == "REQUIRED_USER_SETTING" ]]; then
    fail "${name} is not set"
    continue
  fi
  if [[ ! -d "${path}" ]]; then
    fail "${name} '${path}' does not exist"
    if [[ "${name}" == "scratch_dir" ]]; then
      say "           Scratch directories are created on first use. Force it with:"
      say "             srun --account=${ACCOUNT:-<account>} ls -l /scratch/\$USER"
    fi
    continue
  fi
  if [[ -w "${path}" ]]; then
    ok "${name} '${path}' exists and is writable"
  else
    fail "${name} '${path}' exists but is NOT writable"
  fi
done

# Never use $HOME as a working directory: ARC documents that a full home
# directory causes jobs to fail and blocks Open OnDemand login.
case "${SCRATCH}" in
  "${HOME}"|"${HOME}/"*)
    fail "scratch_dir points inside \$HOME. ARC documentation is explicit that"
    say  "           \$HOME must not be used as a job working directory."
    ;;
esac
say ""

# --- 5. scratch age -----------------------------------------------------------
say "[5] Scratch retention (hard 90-day deletion)"
if [[ -d "${SCRATCH}" ]]; then
  OLD_COUNT=$(find "${SCRATCH}" -type f -mtime "+${WARN_AGE}" 2>/dev/null | wc -l | tr -d ' ')
  if [[ "${OLD_COUNT}" -gt 0 ]]; then
    warn "${OLD_COUNT} file(s) under ${SCRATCH} are older than ${WARN_AGE} days."
    warn "Anything reaching 90 days is deleted automatically and is not recoverable."
    warn "Copy anything you need into ${PROJECT} before then; scratch is not backed up."
  else
    ok "no files older than ${WARN_AGE} days"
  fi
  say "         Reminder: never stage into scratch with 'rsync -t', 'rsync -a',"
  say "         'cp -p' or 'mv' -- they preserve source timestamps, which can make"
  say "         a file you just copied instantly eligible for deletion."
fi
say ""

# --- 5b. rendered Slurm profile -----------------------------------------------
say "[5b] Slurm profile"
PROFILE="${REPO_ROOT}/workflow/profiles/arc/config.yaml"
if [[ ! -f "${PROFILE}" ]]; then
  fail "workflow/profiles/arc/config.yaml not rendered."
  say  "           Run: bash scripts/05_render_slurm_profile.sh"
else
  # Values are Python expressions in a YAML list: - "slurm_account='introtogds'"
  P_ACCT=$(sed -n "s/.*slurm_account='\([^']*\)'.*/\1/p" "${PROFILE}" | head -n1)
  P_PART=$(sed -n "s/.*slurm_partition='\([^']*\)'.*/\1/p" "${PROFILE}" | head -n1)
  if [[ "${P_ACCT}" == "${ACCOUNT}" && "${P_PART}" == "${PARTITION}" ]]; then
    ok "profile matches arc.yaml (account '${P_ACCT}', partition '${P_PART}')"
  else
    fail "profile has drifted from config/arc.yaml"
    say  "           profile : account='${P_ACCT}' partition='${P_PART}'"
    say  "           arc.yaml: account='${ACCOUNT}' partition='${PARTITION}'"
    say  "           Re-render: bash scripts/05_render_slurm_profile.sh"
  fi
  # Value lines only: the file documents the marker convention in its comments.
  if grep -vE '^[[:space:]]*#' "${PROFILE}" | grep -q '@[A-Z_]*@'; then
    fail "profile has unreplaced markers on a value line -- re-render it"
  fi
fi
say ""

# --- 6. software modules ------------------------------------------------------
say "[6] Software modules"
if ! command -v module >/dev/null 2>&1; then
  warn "no module command; skipping (expected off-cluster)"
else
  if [[ ! -f "${MODULES}" ]]; then
    warn "config/modules.yaml not found; skipping module checks"
  else
    # Lines of the form:   key: Module/Version
    while IFS= read -r line; do
      mod="$(printf '%s' "${line}" | sed -n 's/^[[:space:]]*[a-z0-9_]*:[[:space:]]*//p' | sed 's/[[:space:]]*#.*$//')"
      [[ -z "${mod}" || "${mod}" == '""' ]] && continue
      if module spider "${mod}" >/dev/null 2>&1 || module avail "${mod}" 2>&1 | grep -q "${mod%%/*}"; then
        ok "module available: ${mod}"
      else
        fail "module NOT available: ${mod}"
        say  "           Check the exact name with:  module spider ${mod%%/*}"
        say  "           ARC updates its module stack; config/modules.yaml may need"
        say  "           a version bump. Record any change in docs/05_assumptions_register.md."
      fi
    done < <(grep -E '^[[:space:]]*[a-z0-9_]+:[[:space:]]*[A-Za-z]' "${MODULES}")
  fi
fi
say ""

# --- 6b. pdftotext (poppler) ---------------------------------------------------
# Module 20 renders the annotation supplement with `pdftotext -layout`. It is a
# system tool on TinkerCliffs rather than a pinned site module, so it is checked
# here instead of in config/modules.yaml. This is a WARNING, not a failure: the
# check runs on the login node while module 20 runs on a compute node, and
# module 20 itself stops with an explicit message if pdftotext is missing there.
say "[6b] pdftotext (needed by module 20)"
if command -v pdftotext >/dev/null 2>&1; then
  ok "pdftotext: $(pdftotext -v 2>&1 | head -n1)"
else
  warn "pdftotext not on PATH here. Module 20 cannot run without it."
  say  "           Try:  module spider poppler   (macOS: brew install poppler)"
fi
say ""

# --- 7. where am I ------------------------------------------------------------
say "[7] Execution context"
HOSTN="$(hostname -s 2>/dev/null || echo unknown)"
if [[ -n "${SLURM_JOB_ID:-}" ]]; then
  ok "running inside Slurm job ${SLURM_JOB_ID}"
elif [[ "${HOSTN}" == tinkercliffs* || "${HOSTN}" == *login* ]]; then
  ok "on a login node -- correct for this script"
  say  "         Do NOT run analysis steps here. Submit them:"
  say  "           snakemake --profile workflow/profiles/arc"
else
  warn "unrecognised host '${HOSTN}'. If this is not an ARC node, the checks above"
  warn "that were skipped still need to be run on the cluster before submitting."
fi
say ""

# --- summary ------------------------------------------------------------------
say "============================================================"
say "Failures: ${FAILURES}    Warnings: ${WARNINGS}"
say "Report written to: ${REPORT}"
say "============================================================"

if [[ "${FAILURES}" -gt 0 ]]; then
  say ""
  say "Environment is NOT ready. Fix the failures above and run this again."
  exit 1
fi
say ""
say "Environment looks usable. Next: bash scripts/10_fetch_reference_data.sh"
exit 0
