#!/usr/bin/env bash
# =============================================================================
# 10_fetch_reference_data.sh
# =============================================================================
#
# PURPOSE
#   Download every external sequence and annotation record named in
#   config/manifest_accessions.tsv, and derive the machine-readable feature
#   table that the identifier crosswalk depends on.
#
# BIOLOGICAL RATIONALE
#   The comparison this project makes -- symbiont genomes grouped by the STAGE
#   at which they inhibit Legionella -- only means anything if every genome is
#   the one it claims to be and is labelled with the right phenotype evidence.
#   Fetching is therefore driven by the manifest rather than by a list of URLs
#   embedded in a script, so that provenance and phenotype labelling cannot
#   drift apart from the data.
#
# WHERE THIS RUNS
#   On an ARC LOGIN NODE, deliberately. It is I/O-bound rather than compute-
#   bound, finishes in minutes, and needs outbound internet, which compute nodes
#   may not have. ARC documents short interactive work of this kind as
#   acceptable on a login node, and a full run was verified there on 2026-11-13:
#   24 accessions, ~3 minutes, negligible CPU.
#
#   It is one of only two scripts meant for a login node; the other is
#   00_check_environment.sh. Everything that actually computes is submitted
#   through the Snakemake slurm executor -- see workflow/profiles/arc/ -- and
#   must not be run here.
#
#   It CANNOT be run from the development sandbox used to author this pipeline:
#   that environment's egress proxy refuses both ncbi.nlm.nih.gov and
#   ebi.ac.uk. This is expected and is why fetching is a cluster-side step.
#
# WHY ENA RATHER THAN NCBI
#   ENA and NCBI both serve INSDC records, so AP017977.1 from either is the same
#   record. ENA's browser API returns flat files over plain HTTPS with no
#   interactive challenge; www.ncbi.nlm.nih.gov currently serves a browser check
#   to non-interactive clients, which a batch script cannot and should not try
#   to work around. RefSeq-only accessions (GCF_*) are fetched from NCBI's FTP
#   service, which is not behind that check.
#
# INPUTS
#   config/arc.yaml                   (scratch_dir)
#   config/manifest_accessions.tsv    the accessions to fetch
#
# OUTPUTS   (under ${scratch_dir}/resources/)
#   genomes/<accession>.fasta
#   annotations/<accession>.embl
#   annotations/insdc_features.tsv    <- the contract input for 25_build_id_crosswalk.py
#       columns: seqid locus_tag type start end strand is_join product
#   10_fetch_manifest.tsv             what was fetched, when, with what checksum
#   10_fetch_report.txt
#
# PARAMETER CHOICES
#   --no-use-server-timestamps on every download. ARC deletes scratch files by
#   AGE, so a file that arrives carrying a 2019 modification time is eligible
#   for deletion immediately. This flag is not optional here.
#
#   Downloads are retried 3 times with backoff and are checksummed. A truncated
#   genome that silently becomes a short contig is exactly the kind of error
#   that produces a plausible wrong answer downstream.
#
# SOFTWARE
#   curl, gzip, python3 (standard library only). No modules required.
#
# RESOURCES / RUNTIME
#   Single core, < 1 GB RAM. ~10-20 min depending on network, dominated by the
#   Acanthamoeba castellanii Neff assembly (~45 MB compressed).
#
# FAILURE BEHAVIOUR
#   Exits non-zero if any manifest row fails to download or fails its integrity
#   check. Partial downloads are deleted rather than left in place, because a
#   half-written FASTA is worse than a missing one.
#
# CITATIONS
#   ENA browser API: https://www.ebi.ac.uk/ena/browser/api/
#   Accessions and their provenance: config/manifest_accessions.tsv
#
# =============================================================================

set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
CONFIG="${REPO_ROOT}/config/arc.yaml"
MANIFEST="${REPO_ROOT}/config/manifest_accessions.tsv"

if [[ ! -f "${CONFIG}" ]]; then
  echo "ERROR: config/arc.yaml not found. Run scripts/00_check_environment.sh first." >&2
  exit 1
fi

cfg() {
  sed -n "s/^$1:[[:space:]]*//p" "${CONFIG}" | head -n1 | sed 's/[[:space:]]*#.*$//'
}
SCRATCH="$(cfg scratch_dir)"
if [[ -z "${SCRATCH}" || "${SCRATCH}" == "REQUIRED_USER_SETTING" ]]; then
  echo "ERROR: scratch_dir is not set in config/arc.yaml" >&2
  exit 1
fi

RES="${SCRATCH}/resources"
GEN="${RES}/genomes"
ANN="${RES}/annotations"
mkdir -p "${GEN}" "${ANN}"

FETCH_LOG="${RES}/10_fetch_manifest.tsv"
REPORT="${RES}/10_fetch_report.txt"
printf 'accession\tkind\tpath\tbytes\tsha256\tfetched_utc\n' > "${FETCH_LOG}"
: > "${REPORT}"

log() { printf '%s\n' "$*" | tee -a "${REPORT}"; }

ENA_API="https://www.ebi.ac.uk/ena/browser/api"
FAILED=0

# -----------------------------------------------------------------------------
# normalise_accession <accession>
#
#   ENA is the European INSDC node. It serves INSDC records -- GenBank/EMBL
#   accessions and GCA_* assemblies -- and returns HTTP 400 for RefSeq
#   accessions (NC_*, NZ_*, GCF_*), which are NCBI-derived records with no
#   presence in the ENA archive.
#
#   The 2020 paper cites its comparator genomes by RefSeq accession, so a
#   manifest transcribed from the paper will be full of accessions ENA cannot
#   serve. GCF_ and GCA_ share their numeric stem for these genomes, so the
#   rewrite is mechanical and is applied here as a safety net; the manifest
#   itself already carries INSDC accessions.
#
#   RefSeq *nucleotide* accessions have no such mechanical equivalent and are
#   rejected with a pointer to the lookup table, rather than retried three
#   times against an endpoint that structurally cannot answer.
# -----------------------------------------------------------------------------
normalise_accession() {
  local acc="$1"
  case "${acc}" in
    GCF_*)
      local rewritten="GCA_${acc#GCF_}"
      log "    note: ${acc} is RefSeq; ENA cannot serve it. Using ${rewritten}."
      printf '%s' "${rewritten}"
      ;;
    NC_*|NZ_*|NM_*|NR_*)
      log "    ERROR: ${acc} is a RefSeq nucleotide accession. ENA has no such"
      log "           record. Replace it in config/manifest_accessions.tsv with"
      log "           the INSDC equivalent -- see"
      log "           config/verification/refseq_insdc_equivalents.tsv"
      printf '%s' "__REFSEQ_UNSUPPORTED__"
      ;;
    *)
      printf '%s' "${acc}"
      ;;
  esac
}

# -----------------------------------------------------------------------------
# download <url> <destination>
#   Retries with backoff, never preserves the server timestamp, and removes a
#   partial file on failure so a later run cannot mistake it for complete.
# -----------------------------------------------------------------------------
download() {
  local url="$1" dest="$2" attempt=1
  while (( attempt <= 3 )); do
    if curl --fail --silent --show-error --location \
            --connect-timeout 30 --max-time 1800 \
            --retry 0 \
            -o "${dest}.part" "${url}"; then
      if [[ -s "${dest}.part" ]]; then
        mv "${dest}.part" "${dest}"
        touch "${dest}"          # fresh mtime: scratch deletes by age
        return 0
      fi
    fi
    rm -f "${dest}.part"
    log "    attempt ${attempt} failed for ${url}"
    sleep $(( attempt * 5 ))
    attempt=$(( attempt + 1 ))
  done
  return 1
}

# -----------------------------------------------------------------------------
# maybe_gunzip <file>
#   ENA serves some endpoints gzipped regardless of the requested extension --
#   the WGS contig-set endpoint does, the assembly endpoint does not. Saving
#   those bytes under a .fasta name produces a file that every downstream tool
#   reads as corrupt text. Detect by magic number rather than by extension,
#   which is the only reliable signal here.
# -----------------------------------------------------------------------------
maybe_gunzip() {
  local f="$1"
  [[ -s "${f}" ]] || return 0
  if [[ "$(od -An -tx1 -N2 "${f}" | tr -d ' \n')" == "1f8b" ]]; then
    log "    (gzip detected; decompressing)"
    mv "${f}" "${f}.gz"
    gunzip -f "${f}.gz"
    touch "${f}"
  fi
}

# -----------------------------------------------------------------------------
# valid_fasta <file>
#   Non-empty, starts with '>', contains at least one sequence record.
#   Used BEFORE the "already present" shortcut, so that a file left behind by an
#   interrupted or malformed earlier run is re-fetched rather than trusted. A
#   previous version only checked that the file was non-empty, which is how a
#   gzip blob survived two fetch runs wearing a .fasta extension.
# -----------------------------------------------------------------------------
valid_fasta() {
  local f="$1"
  [[ -s "${f}" ]] || return 1
  [[ "$(head -c1 "${f}")" == ">" ]] || return 1
  [[ "$(grep -c '^>' "${f}" 2>/dev/null || echo 0)" -gt 0 ]] || return 1
  return 0
}

record() {
  local acc="$1" kind="$2" path="$3"
  printf '%s\t%s\t%s\t%s\t%s\t%s\n' \
    "${acc}" "${kind}" "${path}" \
    "$(stat -c %s "${path}" 2>/dev/null || stat -f %z "${path}")" \
    "$(sha256sum "${path}" | cut -d' ' -f1)" \
    "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "${FETCH_LOG}"
}

log "============================================================"
log "10_fetch_reference_data.sh"
log "date     : $(date -Is)"
log "scratch  : ${SCRATCH}"
log "manifest : ${MANIFEST}"
log "============================================================"
log ""

# -----------------------------------------------------------------------------
# 1. INSDC nucleotide records (AP*, NC_*) -- sequence and full annotation
# -----------------------------------------------------------------------------
log "[1] INSDC nucleotide records"
while IFS=$'\t' read -r -a f; do
  [[ "${f[0]:-}" =~ ^(//|set)$ ]] && continue
  acc="${f[4]:-}"; atype="${f[5]:-}"
  [[ "${atype}" != "nucleotide" ]] && continue
  # Range accessions (contig sets, e.g. BASK01000001-BASK01001342) are handled
  # separately below -- they are not single records.
  [[ "${acc}" == *-* ]] && continue

  log "  ${acc}"
  acc="$(normalise_accession "${acc}")"
  if [[ "${acc}" == "__REFSEQ_UNSUPPORTED__" ]]; then FAILED=1; continue; fi
  if ! valid_fasta "${GEN}/${acc}.fasta"; then
    download "${ENA_API}/fasta/${acc}" "${GEN}/${acc}.fasta" \
      || { log "    FAILED fasta ${acc}"; FAILED=1; continue; }
    maybe_gunzip "${GEN}/${acc}.fasta"
  fi
  if [[ ! -s "${ANN}/${acc}.embl" ]]; then
    download "${ENA_API}/embl/${acc}" "${ANN}/${acc}.embl" \
      || { log "    FAILED embl ${acc}"; FAILED=1; continue; }
  fi
  record "${acc}" fasta "${GEN}/${acc}.fasta"
  record "${acc}" embl  "${ANN}/${acc}.embl"
  log "    ok ($(grep -c '^>' "${GEN}/${acc}.fasta") sequence(s))"
done < "${MANIFEST}"
log ""

# -----------------------------------------------------------------------------
# 2. Assembly records (GCA_*/GCF_*)
# -----------------------------------------------------------------------------
log "[2] Assembly records"
while IFS=$'\t' read -r -a f; do
  [[ "${f[0]:-}" =~ ^(//|set)$ ]] && continue
  acc="${f[4]:-}"; atype="${f[5]:-}"
  [[ "${atype}" != "assembly" ]] && continue
  [[ -z "${acc}" || "${acc}" == "NA" ]] && continue

  out="${GEN}/${acc}.fasta"
  if valid_fasta "${out}"; then
    log "  ${acc} (already present)"
    continue
  fi
  log "  ${acc}"
  acc="$(normalise_accession "${acc}")"
  if [[ "${acc}" == "__REFSEQ_UNSUPPORTED__" ]]; then FAILED=1; continue; fi
  out="${GEN}/${acc}.fasta"
  if download "${ENA_API}/fasta/${acc}?download=false" "${out}"; then
    maybe_gunzip "${out}"
    record "${acc}" fasta "${out}"
    log "    ok via ENA ($(grep -c '^>' "${out}") sequence(s))"
  else
    # RefSeq-only accessions are not served by the ENA assembly endpoint.
    log "    ENA did not serve it; trying NCBI FTP"
    pre="${acc:0:3}"; d1="${acc:4:3}"; d2="${acc:7:3}"; d3="${acc:10:3}"
    base="https://ftp.ncbi.nlm.nih.gov/genomes/all/${pre}/${d1}/${d2}/${d3}"
    dirname_listing="$(curl --fail --silent --list-only "${base}/" 2>/dev/null | grep "^${acc}" | head -n1 || true)"
    if [[ -n "${dirname_listing}" ]]; then
      url="${base}/${dirname_listing%/}/${dirname_listing%/}_genomic.fna.gz"
      if download "${url}" "${out}.gz"; then
        gunzip -f "${out}.gz" && touch "${out}"
        record "${acc}" fasta "${out}"
        log "    ok via NCBI FTP"
      else
        log "    FAILED ${acc}"; FAILED=1
      fi
    else
      log "    FAILED ${acc} (could not resolve an NCBI FTP path)"; FAILED=1
    fi
  fi
done < "${MANIFEST}"
log ""

# -----------------------------------------------------------------------------
# 3. Contig-set ranges (drafts deposited as WGS contig ranges)
# -----------------------------------------------------------------------------
log "[3] WGS contig sets"
while IFS=$'\t' read -r -a f; do
  [[ "${f[0]:-}" =~ ^(//|set)$ ]] && continue
  acc="${f[4]:-}"
  [[ "${acc}" != *-* || "${acc}" == "NA" ]] && continue
  prefix="${acc%%0*}"            # BASK01000001-... -> BASK
  wgs="${prefix}01"
  out="${GEN}/${wgs}_wgs.fasta"
  log "  ${acc}  (WGS set ${wgs})"
  if valid_fasta "${out}"; then log "    already present"; continue; fi
  if download "${ENA_API}/fasta/${wgs}?download=false" "${out}"; then
    maybe_gunzip "${out}"
    record "${wgs}" fasta "${out}"
    log "    ok ($(grep -c '^>' "${out}") contigs)"
  else
    log "    FAILED ${wgs} -- fetch manually and place at ${out}"; FAILED=1
  fi
done < "${MANIFEST}"
log ""

# -----------------------------------------------------------------------------
# 4. Derive the INSDC feature table (contract input for 25_build_id_crosswalk.py)
# -----------------------------------------------------------------------------
log "[4] Deriving insdc_features.tsv"
python3 - "${ANN}" <<'PY' | tee -a "${REPORT}"
import re, sys, pathlib

ann = pathlib.Path(sys.argv[1])
out = ann / "insdc_features.tsv"
WANT = {"CDS", "tRNA", "rRNA", "ncRNA", "tmRNA"}

rows = []
for embl in sorted(ann.glob("*.embl")):
    text = embl.read_text(errors="replace")
    m = re.match(r"ID\s+(\S+?);", text)
    acc_base = m.group(1) if m else embl.stem
    # ENA serves "AP017977" in the ID line but we key on the versioned name.
    seqid = embl.stem if embl.stem.startswith(acc_base) else acc_base

    # Feature blocks: a key at column 6, continuation lines are blank there.
    for fm in re.finditer(r"^FT   (\S+)\s+(.*(?:\n^FT {19}.*)*)", text, re.M):
        key = fm.group(1)
        if key not in WANT:
            continue
        block = fm.group(2)
        # The location is everything up to the first qualifier line.
        loc_lines, rest = [], []
        for ln in block.split("\n"):
            stripped = ln.replace("FT", "", 1).strip() if ln.startswith("FT") else ln.strip()
            (rest if stripped.startswith("/") or rest else loc_lines).append(stripped)
        loc = "".join(loc_lines).strip()
        qual = "\n".join(rest)

        lt = re.search(r'/locus_tag="([^"]+)"', qual)
        pr = re.search(r'/product="([^"]*(?:\n[^"]*)*)"', qual)
        product = re.sub(r"\s+", " ", pr.group(1)).strip() if pr else ""
        nums = [int(n) for n in re.findall(r"\d+", loc)]
        if not nums:
            continue
        rows.append([
            seqid,
            lt.group(1) if lt else "NA",
            key,
            str(min(nums)),
            str(max(nums)),
            "-" if "complement" in loc else "+",
            "1" if "join" in loc else "0",
            product,
        ])

with out.open("w") as fh:
    fh.write("seqid\tlocus_tag\ttype\tstart\tend\tstrand\tis_join\tproduct\n")
    for r in rows:
        fh.write("\t".join(r) + "\n")

from collections import Counter
per = Counter((r[0], r[2]) for r in rows)
print(f"  wrote {out} ({len(rows)} features)")
for (s, t), n in sorted(per.items()):
    print(f"    {s:16s} {t:6s} {n}")
PY
log ""

# -----------------------------------------------------------------------------
# 5. Integrity gate
# -----------------------------------------------------------------------------
log "[5] Integrity"

# Every FASTA, not just the two with known lengths. The previous version
# checked AP017977.1 and AP017978.1 only, so "all manifest records fetched and
# verified" was true of 2 files out of 24 -- and a gzip blob named .fasta
# passed through it twice before breaking module 30.
BAD=0
for fa in "${GEN}"/*.fasta; do
  [[ -e "${fa}" ]] || continue
  name="$(basename "${fa}")"
  if ! valid_fasta "${fa}"; then
    first2="$(od -An -tx1 -N2 "${fa}" 2>/dev/null | tr -d ' \n')"
    log "  ${name}: NOT VALID FASTA (first bytes: ${first2:-empty})"
    if [[ "${first2}" == "1f8b" ]]; then
      log "      this is gzip data. Delete it and re-run; this script now"
      log "      decompresses automatically:  rm '${fa}'"
    fi
    BAD=1; FAILED=1
  else
    n="$(grep -c '^>' "${fa}")"
    bp="$(grep -v '^>' "${fa}" | tr -d '\n' | wc -c | tr -d ' ')"
    log "  ${name}: ${n} sequence(s), ${bp} bp"
  fi
done
[[ "${BAD}" -eq 0 ]] && log "  all FASTA files parse as FASTA"
log ""
log "  Published-length checks:"
# Accessions are stored WITH their version suffix, because that is what the
# manifest carries and what insdc_features.tsv keys on. An earlier version of
# this loop dropped the suffix and so checked paths that never exist -- the one
# gate that validates sequence length silently never ran, while the script
# reported failure on a run that had succeeded.
for acc in AP017977.1 AP017978.1; do
  fa="${GEN}/${acc}.fasta"
  [[ -s "${fa}" ]] || { log "  MISSING ${fa}"; FAILED=1; continue; }
  len=$(grep -v '^>' "${fa}" | tr -d '\n' | wc -c | tr -d ' ')
  case "${acc}" in
    AP017977.1) want=2586667 ;;
    AP017978.1) want=231307  ;;
  esac
  if [[ "${len}" == "${want}" ]]; then
    log "  ${acc}: ${len} bp  OK (matches the published length)"
  else
    log "  ${acc}: ${len} bp  MISMATCH -- expected ${want}. Download is corrupt or the record changed."
    FAILED=1
  fi
done
log ""

log "============================================================"
if [[ "${FAILED}" -ne 0 ]]; then
  log "RESULT: FAILURES occurred. See above. Do not proceed."
  log "============================================================"
  exit 1
fi
log "RESULT: all manifest records fetched and verified."
log "Fetch log: ${FETCH_LOG}"
log "Next: snakemake --profile workflow/profiles/arc"
log "============================================================"
