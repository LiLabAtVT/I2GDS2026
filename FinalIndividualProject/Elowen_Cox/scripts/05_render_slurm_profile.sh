#!/usr/bin/env bash
# =============================================================================
# 05_render_slurm_profile.sh
# =============================================================================
# PURPOSE
#   Render workflow/profiles/arc/config.yaml from the template, substituting
#   the Slurm settings held in config/arc.yaml.
#
# WHY THIS EXISTS
#   Snakemake parses a profile's default-resources before it loads the
#   configfile, so `config["slurm_account"]` inside a profile is never
#   evaluated -- Slurm receives the literal string and rejects it. Rendering
#   sidesteps evaluation order entirely while keeping config/arc.yaml as the
#   one place a user edits.
#
# INPUTS   config/arc.yaml, workflow/profiles/arc/config.yaml.in
# OUTPUT   workflow/profiles/arc/config.yaml   (gitignored)
#
# RESOURCES  login node, instant.
# FAILURE    exits 1 if a required setting is missing or unreplaced.
# =============================================================================
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
CFG="${ROOT}/config/arc.yaml"
IN="${ROOT}/workflow/profiles/arc.template.yaml"
OUT="${ROOT}/workflow/profiles/arc/config.yaml"

[[ -f "${CFG}" ]] || { echo "ERROR: config/arc.yaml not found. Copy config/arc.example.yaml first." >&2; exit 1; }
[[ -f "${IN}"  ]] || { echo "ERROR: profile template missing: ${IN}" >&2; exit 1; }

get() { sed -n "s/^$1:[[:space:]]*//p" "${CFG}" | head -n1 | sed 's/[[:space:]]*#.*$//; s/^"\(.*\)"$/\1/; s/^'"'"'\(.*\)'"'"'$/\1/'; }

ACCOUNT="$(get slurm_account)"; PARTITION="$(get partition)"
QOS="$(get qos)";               CONSTRAINT="$(get constraint)"

for pair in "slurm_account:${ACCOUNT}" "partition:${PARTITION}" "qos:${QOS}" "constraint:${CONSTRAINT}"; do
  k="${pair%%:*}"; v="${pair#*:}"
  if [[ -z "${v}" || "${v}" == "REQUIRED_USER_SETTING" ]]; then
    echo "ERROR: '${k}' is not set in config/arc.yaml" >&2; exit 1
  fi
done

# The profile directory holds only the rendered config.yaml, which is
# gitignored -- so git, which does not track empty directories, does not create
# it on clone. Without this mkdir the script fails on a fresh clone with
# "No such file or directory", which is precisely the state another group is in
# when they try to reproduce this.
mkdir -p "$(dirname "${OUT}")"

sed -e "s|@SLURM_ACCOUNT@|${ACCOUNT}|g" \
    -e "s|@PARTITION@|${PARTITION}|g" \
    -e "s|@QOS@|${QOS}|g" \
    -e "s|@CONSTRAINT@|${CONSTRAINT}|g" \
    "${IN}" > "${OUT}.tmp"

# Check VALUE lines only. The template explains the @MARKER@ convention in its
# own comments, and an earlier version of this guard matched that explanation
# and refused to render a perfectly good profile.
if grep -vE '^[[:space:]]*#' "${OUT}.tmp" | grep -q '@[A-Z_]*@'; then
  echo "ERROR: unreplaced markers remain in ${OUT}:" >&2
  grep -nvE '^[[:space:]]*#' "${OUT}.tmp" | grep '@[A-Z_]*@' >&2
  rm -f "${OUT}.tmp"; exit 1
fi

# -----------------------------------------------------------------------------
# Replace only on change, and announce it loudly when the profile moves.
#
# WHY THIS MATTERS: the rendered profile is gitignored, so `git pull` never
# updates it. run_workflow.sh used to render only when config.yaml was ABSENT,
# which meant every later edit to arc.template.yaml was invisible on a machine
# that had rendered once. That silently dropped `use-envmodules: true` on ARC:
# rules declaring envmodules: got no modules, module 28 died on `import
# matplotlib`, and module 70 took its SKIPPED path and reported success.
# A config file that cannot be updated is worse than one that is missing.
# -----------------------------------------------------------------------------
if [[ -f "${OUT}" ]] && cmp -s "${OUT}" "${OUT}.tmp"; then
  rm -f "${OUT}.tmp"
  echo "profile unchanged: ${OUT}"
else
  CHANGED=0; [[ -f "${OUT}" ]] && CHANGED=1
  mv "${OUT}.tmp" "${OUT}"
  if (( CHANGED )); then
    echo "*** PROFILE UPDATED -- the template or config/arc.yaml changed since"
    echo "*** this machine last rendered. Settings now in force:"
    for k in use-envmodules use-conda executor jobs; do
      v="$(grep -E "^${k}:" "${OUT}" || true)"
      [[ -n "${v}" ]] && echo "***   ${v}"
    done
  else
    echo "rendered ${OUT}"
  fi
fi
echo "  account=${ACCOUNT}  partition=${PARTITION}  qos=${QOS}  constraint=${CONSTRAINT}"
echo
echo "default-resources Snakemake will read:"
sed -n '/^default-resources:/,/^$/p' "${OUT}" | sed 's/^/  /'

# A stray config*.yaml* beside the real profile can be loaded instead of it.
shopt -s nullglob
strays=( "${ROOT}/workflow/profiles/arc/"config*.yaml.in "${ROOT}/workflow/profiles/arc/"config.*.yaml )
if (( ${#strays[@]} )); then
  echo
  echo "WARNING: extra config-like files in the profile directory may be loaded"
  echo "         instead of config.yaml. Remove them:"
  printf '           %s\n' "${strays[@]}"
fi
