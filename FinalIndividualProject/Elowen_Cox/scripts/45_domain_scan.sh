#!/usr/bin/env bash
# =============================================================================
# 45_domain_scan.sh
# =============================================================================
#
# PURPOSE
#   Test the 2020 paper's structural claim about the tandem F-box cluster with
#   HMMER against Pfam, rather than taking it on report.
#
# THE CLAIM BEING TESTED
#   Yamagishi et al. 2020 state that the 14 tandemly coded genes retain the
#   F-box motif but "lacked the LRR/WD domains", and build a mechanism on that
#   absence: an F-box protein that can dock onto host Skp1 but cannot recruit
#   substrates would act as a dominant-negative competitor, jamming SCF
#   assembly. The entire hypothesis rests on a NEGATIVE domain call.
#
#   A negative result is only meaningful with a stated threshold. "No LRR
#   found" at an unspecified cutoff is not evidence of anything. This script
#   therefore reports, for every protein in the cluster: which domains were
#   found, at what E-value, and -- for the domains claimed absent -- the best
#   score obtained even when it fell below threshold. An absence that is a
#   near-miss is a different fact from an absence that is total.
#
#   Domains examined (Pfam accessions, pinned):
#     PF00646  F-box          the motif claimed present
#     PF12937  F-box-like
#     PF00560  LRR_1          the substrate-binding domains claimed absent
#     PF13855  LRR_8
#     PF00400  WD40
#     PF12796  Ank_2          ankyrin, for the separately reported ANK proteins
#
# CONTROLS, WHICH MATTER MORE THAN THE CLUSTER ITSELF
#   The paper also names five LRR proteins that DO carry an F-box
#   (NCS13_1_0558, 0920, 0921, 1815, 1964 in its own numbering). Those are the
#   internal positive control: if the method cannot detect LRR in proteins the
#   same paper says have LRR, a negative call on the cluster means nothing.
#   Both sets are scanned and reported together.
#
# INPUTS
#   --proteins   panel_proteins.faa from 40_extract_proteomes.py
#   --crosswalk  config/crosswalk_s13_ids.tsv
#   --cluster    config/verification/fbox_cluster_mapping.tsv
#   --pfam       Pfam-A.hmm (pressed). Optional; see below.
#
# OUTPUTS
#   domain_calls.tsv          every protein x every domain, with E-values
#   cluster_architecture.tsv  the cluster and controls, side by side
#   45_domain_report.txt
#
# PFAM DATABASE
#   ~1.5 GB, plus hmmpress. NOT downloaded here, for the same reason CheckM2's
#   database is not: compute-node network access is checked by module 06
#   rather than assumed (pitfall 13), and a large
#   download discovered mid-job is a bad failure. Fetch once on a LOGIN node:
#
#     mkdir -p /projects/<alloc>/pfam && cd /projects/<alloc>/pfam
#     wget --no-use-server-timestamps https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/Pfam-A.hmm.gz
#     gunzip Pfam-A.hmm.gz
#     module load HMMER/3.4-gompi-2023a && hmmpress Pfam-A.hmm
#
#   then set databases.pfam_a in config/arc.yaml to that Pfam-A.hmm.
#   Without it this script reports SKIPPED and still writes the cluster
#   inventory, so the run is not wasted.
#
# SOFTWARE   HMMER 3.4 (ARC module). awk, python3 stdlib.
# RESOURCES  16 cores / 32 GB / 8 h provisioned. A scan of ~2200 proteins
#            against Pfam-A takes well under an hour on 16 cores; the request
#            is deliberately generous and UNPILOTED.
# FAILURE    Exits 1 on missing inputs. Exits 0 with SKIPPED if only Pfam is
#            absent. Exits 2 unless ALL five positive controls show LRR,
#            because a missed control invalidates every negative call in the
#            same run.
#
# CITATIONS
#   Yamagishi J et al. J Hum Genet. 2020;65:41-48, Fig. 4 and Results.
#   Eddy SR. PLoS Comput Biol. 2011;7:e1002195. (HMMER)
#   Mistry J et al. Nucleic Acids Res. 2021;49:D412-D419. (Pfam)
# =============================================================================
set -euo pipefail

PROTEINS=""; CROSSWALK=""; CLUSTER=""; PFAM="${PFAM_A:-}"; OUTDIR=""
while [[ $# -gt 0 ]]; do
  case "$1" in
    --proteins)  PROTEINS="$2";  shift 2 ;;
    --crosswalk) CROSSWALK="$2"; shift 2 ;;
    --cluster)   CLUSTER="$2";   shift 2 ;;
    --pfam)      PFAM="$2";      shift 2 ;;
    --outdir)    OUTDIR="$2";    shift 2 ;;
    *) echo "unknown argument: $1" >&2; exit 1 ;;
  esac
done
[[ -n "${PROTEINS}" && -n "${OUTDIR}" ]] || {
  echo "usage: $0 --proteins <faa> --crosswalk <tsv> --cluster <tsv> [--pfam <hmm>] --outdir <dir>" >&2
  exit 1; }
mkdir -p "${OUTDIR}"
REPORT="${OUTDIR}/45_domain_report.txt"; : > "${REPORT}"
log() { printf '%s\n' "$*" | tee -a "${REPORT}"; }

[[ -s "${PROTEINS}" ]] || { echo "ERROR: no proteins at ${PROTEINS}" >&2; exit 1; }

log "============================================================"
log "45_domain_scan.sh"
log "date     : $(date -Is)"
log "proteins : ${PROTEINS} ($(grep -c '^>' "${PROTEINS}") sequences)"
log "pfam     : ${PFAM:-<not set>}"
log "============================================================"
log ""

if [[ -z "${PFAM}" || ! -s "${PFAM}" ]]; then
  log "SKIPPED -- Pfam-A.hmm not available."
  log ""
  log "Fetch it once on a LOGIN node, then set databases.pfam_a in config/arc.yaml:"
  log "  wget --no-use-server-timestamps \\"
  log "    https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/Pfam-A.hmm.gz"
  log "  gunzip Pfam-A.hmm.gz && hmmpress Pfam-A.hmm"
  log ""
  log "The cluster inventory below is unaffected and is written regardless."
  log ""
  if [[ -s "${CLUSTER}" ]]; then
    log "F-box cluster, both namespaces (from the verified crosswalk):"
    # $1 != "migap_id" drops the header row, which otherwise prints as
    # "length_bp bp" because the literal unit is appended to every field.
    awk -F'\t' '$0 !~ /^#/ && $1 != "migap_id" && NF > 5 {printf "  %-16s %-16s %6s bp  %s  %s\n", $1, $2, $5, $6, $8}' "${CLUSTER}" \
      | tee -a "${REPORT}"
  fi
  log ""

  # Snakemake requires a rule to produce its declared outputs, so the skip path
  # must still write domain_calls.tsv. It is written with an explicit SKIPPED
  # marker and no data rows -- NOT silently empty, which is the failure mode
  # that makes a missing analysis indistinguishable from a null result.
  # Consumers (module 65) must check for this marker and refuse to draw a
  # figure from a scan that never ran.
  {
    echo "# SKIPPED: no Pfam database was available when this ran."
    echo "# No domain scan was performed. This file exists only to satisfy the"
    echo "# workflow's output contract. Do NOT interpret the absence of rows as"
    echo "# the absence of domains. Set databases.pfam_a in config/arc.yaml and"
    echo "# re-run to get real calls."
    printf 'locus_tag\tpfam_accession\tdomain\tbest_evalue\tpasses_threshold\tthreshold\n'
  } > "${OUTDIR}/domain_calls.tsv"
  # cluster_architecture.tsv is the rule's other declared output. Same
  # reasoning: marked SKIPPED, header only, never silently empty. Module 65
  # checks for this marker and draws a figure that states why it is blank.
  {
    echo "# SKIPPED: no Pfam database was available when this ran."
    echo "# No domain scan was performed. Absence of rows is NOT absence of"
    echo "# domains. Set databases.pfam_a in config/arc.yaml and re-run."
    printf 'migap_id\tinsdc_locus_tag\tlength_bp\tfbox_evalue\tlrr_evalue\twd40_evalue\tank_evalue\tfbox_present\tlrr_present\twd40_present\n'
  } > "${OUTDIR}/cluster_architecture.tsv"
  log "Wrote ${OUTDIR}/domain_calls.tsv and ${OUTDIR}/cluster_architecture.tsv, both marked SKIPPED (no data rows)."
  log ""
  log "RESULT: SKIPPED (no Pfam). Nothing is broken; supply Pfam and re-run."
  exit 0
fi

command -v hmmscan >/dev/null 2>&1 || {
  echo "ERROR: hmmscan not on PATH. module load HMMER/3.4-gompi-2023a" >&2; exit 1; }

# --- Pfam provenance ------------------------------------------------------------
# E-values depend on the Pfam release (model set and database size), so the
# release actually used is recorded in the report rather than assumed.
# Pfam.version sits beside Pfam-A.hmm when it was fetched from the EBI FTP;
# the md5 identifies the exact file either way.
log "Pfam provenance:"
PFAM_DIR="$(dirname "${PFAM}")"
if [[ -s "${PFAM_DIR}/Pfam.version" ]]; then
  sed 's/^/  /' "${PFAM_DIR}/Pfam.version" | tee -a "${REPORT}"
else
  log "  Pfam.version not found beside Pfam-A.hmm -- release not recorded by file."
fi
log "  models   : $(grep -c '^NAME ' "${PFAM}") HMMs in Pfam-A.hmm"
log "  md5      : $(md5sum "${PFAM}" | cut -d' ' -f1)"
log "  hmmscan  : $(hmmscan -h 2>/dev/null | sed -n 's/^# HMMER /HMMER /p' | head -n1)"
log ""

THREADS="${SLURM_CPUS_PER_TASK:-4}"
DOMTBL="${OUTDIR}/pfam_domtbl.txt"
log "Running hmmscan against Pfam-A on ${THREADS} threads ..."
# Deliberately NOT --cut_ga. Pfam's gathering thresholds are the right default
# for "which domains does this protein have", but the question here is the
# opposite one: how close did a domain claimed ABSENT come to being detected?
# A permissive -E keeps sub-threshold hits in the output so a near-miss can be
# distinguished from a total absence. The reporting threshold is applied
# afterwards, in 45b, and is stated in the output.
hmmscan --cpu "${THREADS}" --domtblout "${DOMTBL}" -E 1 --domE 1 \
        "${PFAM}" "${PROTEINS}" > "${OUTDIR}/hmmscan_stdout.txt" 2>&1
log "  done"
log ""

python3 "$(dirname "$0")/45b_summarise_domains.py" \
    --domtbl "${DOMTBL}" --proteins "${PROTEINS}" \
    --cluster "${CLUSTER}" --crosswalk "${CROSSWALK}" \
    --outdir "${OUTDIR}" | tee -a "${REPORT}"
