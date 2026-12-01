#!/usr/bin/env bash
# =============================================================================
# run_workflow.sh
# =============================================================================
#
# PURPOSE
#   Run the workflow without having to remember which module to load or which
#   profile to point at. Everything after the script name is passed straight
#   through to snakemake.
#
#     bash scripts/run_workflow.sh gates_only
#     bash scripts/run_workflow.sh -n              # dry run
#     bash scripts/run_workflow.sh --unlock
#
# WHY THIS EXISTS
#   `module load` does not survive a new shell, so every fresh login fails with
#   'snakemake: command not found'. That is a trivial problem for someone who
#   already knows the answer and a confusing one for someone reproducing this
#   work for the first time -- which, on 3 December, is the whole point. It also
#   keeps the pinned snakemake version in config/modules.yaml instead of in
#   people's muscle memory, so bumping it is a one-line change in one place.
#
# WHAT IT DOES
#   1. makes `module` available in a non-interactive shell, if it is not already
#   2. loads the snakemake version pinned in config/modules.yaml
#   3. re-renders the Slurm profile every run, so a template change can never
#      go unnoticed on a machine that rendered once (the profile is gitignored,
#      so git pull cannot update it)
#   4. runs snakemake with --profile workflow/profiles/arc
#
# INPUTS   config/modules.yaml, config/arc.yaml
# OUTPUT   whatever snakemake produces; exit code is snakemake's own.
#          Also runs scripts/08_pilot_resources.py afterwards on the login
#          node, which writes a measured-usage table and a PROPOSED resource
#          block into logs/. That step is read-only, proposes only, and can
#          never change this script's exit code.
#
# RESOURCES
#   Login node. This script only submits -- the work happens in Slurm jobs.
#
# FAILURE BEHAVIOUR
#   Exits 1 with a specific message if the module system cannot be initialised,
#   if the pinned module is not in config/modules.yaml, or if the module fails
#   to load. It does not fall back to a snakemake found on PATH: a different
#   version is exactly the kind of silent difference this pipeline tries to
#   avoid.
# =============================================================================
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
MODULES="${ROOT}/config/modules.yaml"
PROFILE_DIR="${ROOT}/workflow/profiles/arc"

# --- 0. selftest is not a snakemake target ------------------------------------
# It runs the modules directly, collecting failures rather than stopping at the
# first, so one development cycle finds several bugs instead of one. Handled
# here so that the selftest is reachable like any other target.
if [[ "${1:-}" == "selftest" ]]; then
  shift
  exec bash "${ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}/scripts/99_selftest.sh" "$@"
fi

# --- 1. make `module` usable in a non-interactive shell -----------------------
if ! command -v module >/dev/null 2>&1; then
  for init in /etc/profile.d/lmod.sh /etc/profile.d/modules.sh \
              /usr/share/lmod/lmod/init/bash /opt/apps/lmod/lmod/init/bash; do
    # shellcheck disable=SC1090
    [[ -r "${init}" ]] && source "${init}" && break
  done
fi
if ! command -v module >/dev/null 2>&1; then
  echo "ERROR: no module system found. Are you on an ARC node?" >&2
  echo "       If you are running somewhere without Lmod, load snakemake" >&2
  echo "       yourself and call snakemake directly:" >&2
  echo "         snakemake --profile workflow/profiles/arc $*" >&2
  exit 1
fi

# --- 2. load the pinned snakemake --------------------------------------------
SNAKEMAKE_MODULE="$(sed -n 's/^snakemake:[[:space:]]*//p' "${MODULES}" | head -n1 | sed 's/[[:space:]]*#.*$//')"
if [[ -z "${SNAKEMAKE_MODULE}" ]]; then
  echo "ERROR: no 'snakemake:' entry in ${MODULES}" >&2
  exit 1
fi

module reset >/dev/null 2>&1 || true
if ! module load "${SNAKEMAKE_MODULE}" 2>/dev/null; then
  echo "ERROR: could not load ${SNAKEMAKE_MODULE}" >&2
  echo "       ARC rotates its software stack. Check the current name with:" >&2
  echo "         module spider snakemake" >&2
  echo "       then update config/modules.yaml AND record the change in" >&2
  echo "       docs/05_assumptions_register.md -- a version bump can move results." >&2
  exit 1
fi

# --- 3. render the profile if a clone has not got one ------------------------
# ALWAYS render, never "only if missing". The profile is gitignored, so a pull
# cannot update it; rendering only when absent meant a machine that had
# rendered once could never pick up a template change. Rendering is idempotent
# given the same config/arc.yaml, and the render script replaces the file only
# when the content actually differs, so this costs nothing and closes the hole.
bash "${ROOT}/scripts/05_render_slurm_profile.sh"
echo

# --- 4. run -------------------------------------------------------------------
echo "snakemake : ${SNAKEMAKE_MODULE}  ($(snakemake --version 2>/dev/null || echo 'version unknown'))"
echo "profile   : ${PROFILE_DIR}"
echo "arguments : $*"
echo
# NOT `exec`. exec REPLACES this shell with snakemake, so nothing written
# after it ever runs -- appending a step below an exec is a silent no-op that
# looks exactly like a step that ran and did nothing. The exit code is still
# snakemake's own; it is captured here and re-raised at the end.
set +e
snakemake --profile "${PROFILE_DIR}" "$@"
SNAKE_RC=$?
set -e

# --- 5. resource pilot: measure what those jobs used --------------------------
# Read-only, and it runs HERE because this is the login node: seff and sacct
# read Slurm's accounting database, which exists on the cluster and nowhere
# else. This is also the freshest moment to ask -- accounting is purged on a
# site retention window, so job IDs stop resolving if nobody looks.
#
# It PROPOSES ONLY. config/arc.yaml is never written, by this call or any
# other; the selftest hashes that file around the script to keep it so. So
# running it automatically cannot resize a cluster request on its own.
#
# NEVER FATAL. A missing seff, an empty log tree or a parse failure must not
# turn a successful pipeline run into a failed one, so every outcome is
# swallowed and the snakemake exit code is what this script returns.
echo
echo "== resource pilot (proposes only; nothing is applied) =="
python3 "${ROOT}/scripts/08_pilot_resources.py" --outdir "${ROOT}/logs" \
  || echo "   resource pilot did not complete; this does not affect the run."
# Accounting can lag a few seconds behind job completion, so jobs that just
# finished may show as unresolved and get picked up next run. That is normal
# and the script reports it as such rather than as an error.

exit "${SNAKE_RC}"
