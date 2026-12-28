#!/usr/bin/env bash
## =============================================================================
## 00_download_AAA_AtoMx_export.sh
## Downloads the AtoMx export (Seurat object, flatFiles/, md5sum/) over SFTP and checks it.
## Same code as the workbook page "Retrieving the AtoMx export" (Parts 1-6).
## AtoMx slide of this study: AC20260629_AAA3
## AtoMx output folder (export ID): AAATomset2July202_13_09_2026_2_36_56_198 (finished Sep 13, 2026)
##
## HOW TO RUN (Terminal):
##   cd /Users/maryamuhabilausman/Desktop/Cosmx_analysis/Unsupervised_clustering_latest/AAA
##   chmod +x 00_download_AAA_AtoMx_export.sh      # once: allows the file to run as a program
##   ./00_download_AAA_AtoMx_export.sh             # details, download, check
## One step only:  ./00_download_AAA_AtoMx_export.sh details | download | check
## Needs lftp:     brew install lftp
## Put your AtoMx login e-mail in ATOMX_USER below; the password is asked when the script runs.
## =============================================================================

## ---- Part 1 of 6: settings
set -euo pipefail

## ---- settings                                                              <- change here if needed
HOST="eu.export.atomx.nanostring.eu"
PORT=22
ATOMX_USER="<your AtoMx login e-mail>"
EXPORT_NAME="AAATomset2July202_13_09_2026_2_36_56_198"  # Output Folder Name shown by AtoMx for this export
EXPORT_PATTERN="AAA"                                    # part of the export folder name (case-insensitive); slide AC20260629_AAA3
DATA_DIR="/Volumes/Untitled 2/Celltyping_Dec/AAA/Download"
DETAILS="${DATA_DIR}/AtoMx_export_details"           # listings, logs and the file check
PARALLEL=4
WANTED_DIRS="flatFiles md5sum"                          # DecodedFiles, TileDB skipped
WANTED_FILES="seuratObject_*.RDS"


## ---- Part 2 of 6: log file, password and connection
STEP="${1:-all}"
mkdir -p "${DATA_DIR}" "${DETAILS}"
STAMP="$(date +%Y%m%d_%H%M%S)"
LOG="${DETAILS}/download_log_${STAMP}.txt"
echo "AAA AtoMx export  |  step: ${STEP}  |  $(date)" | tee -a "${LOG}"

ask_password() {
  if [ -z "${LFTP_PASSWORD:-}" ]; then
    read -r -s -p "AtoMx password for ${ATOMX_USER}: " LFTP_PASSWORD; echo
    export LFTP_PASSWORD
  fi
}
run_lftp() {
  lftp --env-password -u "${ATOMX_USER}" -p "${PORT}" \
       -e "set sftp:auto-confirm yes; set net:max-retries 10; set net:reconnect-interval-base 15; \
           set net:timeout 60; set xfer:clobber on; $1; bye" "sftp://${HOST}" 2>&1 | tee -a "${LOG}"
}


## ---- Part 3 of 6: finding the export on the server
## ---- which export folder (EXPORT_NAME, else the saved one, else search the server)
find_export() {
  if [ -z "${EXPORT_NAME}" ] && [ -s "${DETAILS}/export_name.txt" ]; then
    EXPORT_NAME="$(head -1 "${DETAILS}/export_name.txt")"
    echo "export id from ${DETAILS}/export_name.txt: ${EXPORT_NAME}" | tee -a "${LOG}"
  fi
  if [ -z "${EXPORT_NAME}" ]; then
    command -v lftp >/dev/null 2>&1 || { echo "STOPPED: install lftp (brew install lftp) or set EXPORT_NAME"; exit 1; }
    echo "---- searching the server for an export folder containing '${EXPORT_PATTERN}'" | tee -a "${LOG}"
    run_lftp "cls -1 / > \"${DETAILS}/remote_root_listing.txt\""
    CANDS="$(sed 's#/$##; s#^/##' "${DETAILS}/remote_root_listing.txt" | grep -i -- "${EXPORT_PATTERN}" || true)"
    N="$(printf '%s\n' "${CANDS}" | grep -c . || true)"
    echo "every folder on the server:" | tee -a "${LOG}"; cat "${DETAILS}/remote_root_listing.txt" | tee -a "${LOG}"
    if [ "${N}" -eq 1 ]; then
      EXPORT_NAME="${CANDS}"
    elif [ "${N}" -eq 0 ]; then
      echo "STOPPED: no folder containing '${EXPORT_PATTERN}' on the server (export not finished yet?)." | tee -a "${LOG}"
      echo "         See the list above; set EXPORT_NAME in this script and run again." | tee -a "${LOG}"; exit 1
    else
      echo "STOPPED: ${N} folders contain '${EXPORT_PATTERN}':" | tee -a "${LOG}"; printf '%s\n' "${CANDS}" | tee -a "${LOG}"
      echo "         copy the right one into EXPORT_NAME at the top of this script and run again." | tee -a "${LOG}"; exit 1
    fi
  fi
  echo "${EXPORT_NAME}" > "${DETAILS}/export_name.txt"
  REMOTE="/${EXPORT_NAME}"
  LOCAL="${DATA_DIR}/AtoMx_${EXPORT_NAME}"
  mkdir -p "${LOCAL}"
  echo "export: ${EXPORT_NAME}  ->  ${LOCAL}" | tee -a "${LOG}"
}


## ---- Part 4 of 6: step 1, details
## ---- step 1: export details
step_details() {
  echo "---- details: ${REMOTE}" | tee -a "${LOG}"
  CMDS="cd \"${REMOTE}\"; ls -l > \"${DETAILS}/remote_top_level.txt\""
  for d in ${WANTED_DIRS}; do
    CMDS="${CMDS}; find -l ${d} > \"${DETAILS}/remote_${d}_files_with_sizes.txt\"; du -sh ${d} >> \"${DETAILS}/remote_download_sizes.txt\""
  done
  : > "${DETAILS}/remote_download_sizes.txt"
  run_lftp "${CMDS}"
  cat "${DETAILS}/remote_top_level.txt" | tee -a "${LOG}"
  echo "sizes of what will be downloaded:" | tee -a "${LOG}"; cat "${DETAILS}/remote_download_sizes.txt" | tee -a "${LOG}"
  if ! grep -qi "seuratObject" "${DETAILS}/remote_top_level.txt"; then
    echo "WARNING: no seuratObject*.RDS in the export yet - is the AtoMx export finished?" | tee -a "${LOG}"
  fi
  df -h "${DATA_DIR}" | tee "${DETAILS}/local_free_space_before_download.txt" | tee -a "${LOG}"
}


## ---- Part 5 of 6: step 2, download
## ---- step 2: download (resumes; skips files already complete)
step_download() {
  command -v lftp >/dev/null 2>&1 || { echo "STOPPED: lftp is not installed. brew install lftp" | tee -a "${LOG}"; exit 1; }
  echo "---- download: ${WANTED_FILES} ${WANTED_DIRS} from ${REMOTE} -> ${LOCAL}" | tee -a "${LOG}"
  KEEP_AWAKE=""; command -v caffeinate >/dev/null 2>&1 && KEEP_AWAKE="caffeinate -i -s"
  CMDS="lcd \"${LOCAL}\"; cd \"${REMOTE}\"; mget -c ${WANTED_FILES}"
  for d in ${WANTED_DIRS}; do
    CMDS="${CMDS}; mirror --continue --parallel=${PARALLEL} --verbose=1 ${d} \"${LOCAL}/${d}\""
  done
  ${KEEP_AWAKE} lftp --env-password -u "${ATOMX_USER}" -p "${PORT}" \
    -e "set sftp:auto-confirm yes; set net:max-retries 10; set net:reconnect-interval-base 15; set net:timeout 60; \
        ${CMDS}; bye" "sftp://${HOST}" 2>&1 | tee -a "${LOG}"
  echo "download finished: $(date)" | tee -a "${LOG}"
}


## ---- Part 6 of 6: step 3, check, and running the chosen step
## ---- step 3: check what arrived
step_check() {
  echo "---- check: ${LOCAL}" | tee -a "${LOG}"
  ( cd "${LOCAL}" && find . -type f -exec ls -l {} \; ) > "${DETAILS}/local_files_with_sizes.txt"
  du -sh "${LOCAL}" | tee "${DETAILS}/local_total_size.txt" | tee -a "${LOG}"
  CHECK="${DETAILS}/files_needed_by_the_R_scripts.txt"
  {
    echo "Files needed by the AAA R scripts (found = path; MISSING = not in the download)"
    echo "checked: $(date)"
    for pat in "seuratObject*.RDS" "*_tx_file.csv.gz" "*_fov_positions_file.csv.gz" "*_metadata_file.csv.gz" \
               "*_exprMat_file.csv.gz" "*polygons.csv.gz"; do
      hits="$(find "${LOCAL}" -type f -iname "${pat}" 2>/dev/null || true)"
      if [ -n "${hits}" ]; then echo "found   ${pat}:"; echo "${hits}" | sed 's/^/          /'
      else echo "MISSING ${pat}"; fi
    done
  } | tee "${CHECK}" | tee -a "${LOG}"
  MD5OUT="${DETAILS}/md5_check.txt"; : > "${MD5OUT}"
  if [ -d "${LOCAL}/md5sum" ]; then
    find "${LOCAL}/md5sum" -type f -print0 | xargs -0 cat 2>/dev/null | tr -d '\r' | while read -r sum name rest; do
      [ -z "${name:-}" ] && continue
      case "${sum}" in *[!0-9a-fA-F]*|"") continue ;; esac
      [ "${#sum}" -ne 32 ] && continue
      f="$(find "${LOCAL}" -type f -name "$(basename "${name#\*}")" -not -path "*/md5sum/*" | head -1)"
      if [ -z "${f}" ]; then echo "not downloaded  $(basename "${name}")" >> "${MD5OUT}"; continue; fi
      got="$(md5 -q "${f}" 2>/dev/null || md5sum "${f}" | cut -d' ' -f1)"
      if [ "${got}" = "${sum}" ]; then echo "OK              ${f#${LOCAL}/}" >> "${MD5OUT}"
      else echo "MD5 MISMATCH    ${f#${LOCAL}/}  (delete this file, then re-run: ./00_download_AAA_AtoMx_export.sh download)" >> "${MD5OUT}"; fi
    done
    grep -v "^not downloaded" "${MD5OUT}" | tee -a "${LOG}" || true
    echo "$(grep -c '^OK' "${MD5OUT}" || true) OK, $(grep -c 'MISMATCH' "${MD5OUT}" || true) mismatched -> ${MD5OUT}" | tee -a "${LOG}"
  else
    echo "no md5sum folder downloaded - md5 check skipped" | tee -a "${LOG}"
  fi
}

case "${STEP}" in
  details)  command -v lftp >/dev/null 2>&1 && ask_password; find_export; step_details ;;
  download) command -v lftp >/dev/null 2>&1 && ask_password; find_export; step_download ;;
  check)    find_export; step_check ;;
  all)      command -v lftp >/dev/null 2>&1 && ask_password; find_export; step_details; step_download; step_check ;;
  *)        echo "usage: $0 [details|download|check|all]"; exit 1 ;;
esac
unset LFTP_PASSWORD
