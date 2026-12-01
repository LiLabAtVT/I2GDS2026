#!/usr/bin/env bash
# =============================================================================
# 09_run_detached.sh
# =============================================================================
# PURPOSE
#   Run the workflow on ARC so that it SURVIVES the connection that started it.
#
# WHY THIS EXISTS
#   ship.sh ran `ssh ARC bash scripts/run_workflow.sh` in the foreground. When
#   a VPN drops, the SSH session dies, the remote shell gets SIGHUP, and
#   Snakemake dies with it -- mid-run, holding its directory lock.
#
#   What does NOT die is the work. Snakemake submits each rule to Slurm, and a
#   submitted job is owned by the scheduler, not by whatever submitted it. So a
#   dropped VPN leaves compute jobs running happily on nodes while the process
#   meant to collect them is gone. The run looks failed and is not; the results
#   land on scratch with nobody to notice.
#
#   Detaching separates the two concerns. The workflow runs under setsid with
#   its own session, so no hangup reaches it. The terminal attaches to its log
#   and can be lost and re-attached freely.
#
# SUBCOMMANDS
#   start [args...]   launch detached; refuses if a run is already live
#   status            RUNNING <pid> | IDLE | DONE <rc>
#   attach            follow the log until the run ends (safe to interrupt)
#   rc                exit code of the last completed run
#   unlock            clear a stale Snakemake lock, loudly
#
# FAILURE BEHAVIOUR
#   `start` refuses while a run is live rather than launching a second one:
#   two Snakemake processes over one working directory corrupt each other's
#   state, and the second would fail on the lock anyway, which reads as the
#   first having failed.
#
# SOFTWARE   bash, setsid, GNU tail (--pid). ARC login node.
# =============================================================================
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "${ROOT}"

STATE=".snakemake"
PIDF="${STATE}/ship_run.pid"
RCF="${STATE}/ship_run.rc"
RUNLOG="logs/run_current.log"
mkdir -p "${STATE}" logs

live_pid() {
  [[ -f "${PIDF}" ]] || return 1
  local p; p="$(cat "${PIDF}" 2>/dev/null || true)"
  [[ -n "${p}" ]] || return 1
  kill -0 "${p}" 2>/dev/null || return 1
  echo "${p}"
}

case "${1:-status}" in
  status)
    if p="$(live_pid)"; then echo "RUNNING ${p}"
    elif [[ -f "${RCF}" ]]; then echo "DONE $(cat "${RCF}")"
    else echo "IDLE"; fi
    ;;

  rc)
    [[ -f "${RCF}" ]] && cat "${RCF}" || echo "unknown"
    ;;

  unlock)
    # Only ever when nothing is live. Unlocking under a running Snakemake is
    # how two processes end up writing one working directory.
    if p="$(live_pid)"; then
      echo "REFUSED: run ${p} is live; not unlocking." >&2; exit 2
    fi
    if [[ -d "${STATE}/locks" ]] && [[ -n "$(ls -A "${STATE}/locks" 2>/dev/null)" ]]; then
      echo "Stale Snakemake lock found -- a previous run died without releasing it."
      echo "Clearing it. If a run really is active elsewhere, stop now."
      bash scripts/run_workflow.sh --unlock || true
    else
      echo "No stale lock."
    fi
    ;;

  start)
    shift
    if p="$(live_pid)"; then
      echo "ALREADY RUNNING ${p} -- not starting a second run." >&2
      echo "Attach to it instead; two Snakemake processes over one working" >&2
      echo "directory corrupt each other's state." >&2
      exit 2
    fi
    if [[ -d "${STATE}/locks" ]] && [[ -n "$(ls -A "${STATE}/locks" 2>/dev/null)" ]]; then
      echo "Clearing a stale lock left by a previous run before starting."
      bash scripts/run_workflow.sh --unlock || true
    fi
    rm -f "${RCF}"
    : > "${RUNLOG}"
    # setsid + nohup + closed stdin: a hangup on the launching SSH session
    # cannot reach this process group.
    setsid nohup bash -c \
      "bash scripts/run_workflow.sh $* ; echo \$? > '${RCF}'" \
      >> "${RUNLOG}" 2>&1 < /dev/null &
    echo $! > "${PIDF}"
    sleep 1
    echo "STARTED $(cat "${PIDF}")  log: ${RUNLOG}"
    ;;

  attach)
    if p="$(live_pid)"; then
      # --pid makes tail exit when the run does, so the caller is not left
      # hanging on a finished run.
      tail -n +1 -f --pid="${p}" "${RUNLOG}" 2>/dev/null || true
    else
      [[ -f "${RUNLOG}" ]] && cat "${RUNLOG}" || echo "(no run log yet)"
    fi
    ;;

  *) echo "usage: $0 {start [args]|status|attach|rc|unlock}" >&2; exit 1 ;;
esac
