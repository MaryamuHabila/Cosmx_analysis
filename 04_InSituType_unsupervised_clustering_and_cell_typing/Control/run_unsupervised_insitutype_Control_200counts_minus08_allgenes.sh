#!/bin/bash
# Control (QC03_04_05_06_07_08_minus_one_09_200counts, 7 sections)
#   200counts, all genes, all cells; N candidates 8, 10, 11, 12, 14, 16, 18
# Output: /Volumes/Untitled 2/Celltyping_Dec/Control/QC03_04_05_06_07_08_minus_one_09_200counts/Results/Control_200counts_minus08_allgenes
# NOTE: the R script Control_Script4_Unsupervised_InSituType_Dec14.R is the usual way to run this analysis (it finds the input
#       object(s) from config_<slide>.yaml and replaces earlier results). This launcher uses the DATASETS paths written
#       in the .py; check them first with --check-only.
# Run:
#   cd /Users/maryamuhabilausman/Desktop/Cosmx_analysis/Unsupervised_clustering_latest/terminal/Dec14_2026
#   bash run_unsupervised_insitutype_Control_200counts_minus08_allgenes.sh --check-only     (checks objects + sections, then stops)
#   bash run_unsupervised_insitutype_Control_200counts_minus08_allgenes.sh                  (full run; re-run the same command to resume)
set -o pipefail
cd "$(dirname "$0")"
OUT="/Volumes/Untitled 2/Celltyping_Dec/Control/QC03_04_05_06_07_08_minus_one_09_200counts/Results/Control_200counts_minus08_allgenes"
PYTHON="${PYTHON:-python}"
THREADS="${THREADS:-4}"     # 4 if other runs are going at the same time; THREADS=10 bash ... when it runs alone
export OMP_NUM_THREADS=$THREADS OPENBLAS_NUM_THREADS=$THREADS MKL_NUM_THREADS=$THREADS VECLIB_MAXIMUM_THREADS=$THREADS NUMBA_NUM_THREADS=$THREADS
if [ ! -d "/Volumes/Untitled 2" ]; then echo "ERROR: external drive 'Untitled 2' is not mounted"; exit 1; fi
for f in "/Volumes/Untitled 2/Celltyping_Dec/Control/QC03_04_05_06_07_08_minus_one_09_200counts/seurat_QC_filtered_removed_QC03_04_05_06_07_08_minus_one_09_200counts.RDS"; do
  if [ ! -f "$f" ]; then echo "ERROR: input not found: $f"; exit 1; fi
done
mkdir -p "$OUT"
echo "=== $(date) | unsupervised_insitutype_Control_200counts_minus08_allgenes.py | output: $OUT" | tee -a "$OUT/run_log.txt"
caffeinate -i "$PYTHON" -u unsupervised_insitutype_Control_200counts_minus08_allgenes.py --threads "$THREADS" "$@" 2>&1 | tee -a "$OUT/run_log.txt"
echo "=== finished $(date) (exit ${PIPESTATUS[0]})" | tee -a "$OUT/run_log.txt"
