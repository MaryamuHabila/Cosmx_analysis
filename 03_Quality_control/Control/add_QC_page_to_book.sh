#!/usr/bin/env bash
## =============================================================================
## add_QC_page_to_book.sh - adds the Quality control page to the Control workbook
## =============================================================================
## Why this script exists: a Quarto book renders from the folder that holds its
## _quarto.yml, and every chapter listed there must sit in that same folder.
## Rendering 03_quality_control.qmd from a download folder fails with
##   "Book chapter '01_atomx_export.qmd' not found"
## because pages 01 and 02 are not in that folder.
##
## This script:
##   1. copies 03_quality_control.qmd into the book folder (an older copy is kept as .bak_<date>)
##   2. copies Control_Script2_Quality_Control.R into the script folder
##   3. adds 03_quality_control.qmd to YOUR _quarto.yml (it does not replace your file; a backup is kept)
##   4. checks that every chapter listed in _quarto.yml exists. If a chapter is listed under another
##      name than the file on disk (e.g. 01_atomx_export.qmd vs 01_retrieving_data_from_AtoMx.qmd)
##      and only one file has that number, the name in _quarto.yml is corrected. Otherwise it stops
##      and says which file is missing.
##   5. adds the Quality control row to index.qmd if it is not there (and updates an older row of this script)
##
## RUN (Terminal), from the folder where you unzipped these files:
##   bash add_QC_page_to_book.sh
## The book folder (the one holding _quarto.yml) is found by itself if these files were unzipped
## anywhere inside it; otherwise BOOK_DIR below is used. Afterwards, render the page that is IN the
## book folder: rendering the copy left in the unzipped folder gives "Book chapter ... not found".
## =============================================================================
set -euo pipefail

BOOK_DIR="/Users/maryamuhabilausman/Desktop/ST_Quato/Quarto_Control"                              # <- change here
SCRIPT_DIR="/Users/maryamuhabilausman/Desktop/Cosmx_analysis/Unsupervised_clustering_latest/Control" # <- change here

SRC_DIR="$(cd "$(dirname "$0")" && pwd)"
## the book folder is found by itself: the nearest folder above this one that holds _quarto.yml
## (so it works wherever inside the book you unzipped these files); BOOK_DIR above is used only if none is found
d="$(dirname "$SRC_DIR")"
while [ "$d" != "/" ]; do
  if [ -f "$d/_quarto.yml" ]; then BOOK_DIR="$d"; break; fi
  d="$(dirname "$d")"
done
echo "book folder: $BOOK_DIR"
STAMP="$(date +%Y%m%d_%H%M%S)"
PAGE="03_quality_control.qmd"
RSCRIPT="Control_Script2_Quality_Control.R"
YML="$BOOK_DIR/_quarto.yml"

[ -f "$YML" ] || { echo "STOP: no _quarto.yml in $BOOK_DIR - check BOOK_DIR at the top of this script"; exit 1; }
[ -f "$SRC_DIR/$PAGE" ] || { echo "STOP: $PAGE is not next to this script ($SRC_DIR)"; exit 1; }

## 1. the page
if [ "$SRC_DIR" != "$BOOK_DIR" ]; then
  [ -f "$BOOK_DIR/$PAGE" ] && cp "$BOOK_DIR/$PAGE" "$BOOK_DIR/$PAGE.bak_$STAMP" && echo "kept old page as $PAGE.bak_$STAMP"
  cp "$SRC_DIR/$PAGE" "$BOOK_DIR/$PAGE"
  echo "copied $PAGE -> $BOOK_DIR"
fi

## 2. the R script
if [ -f "$SRC_DIR/$RSCRIPT" ]; then
  if [ -d "$SCRIPT_DIR" ]; then
    [ -f "$SCRIPT_DIR/$RSCRIPT" ] && cp "$SCRIPT_DIR/$RSCRIPT" "$SCRIPT_DIR/$RSCRIPT.bak_$STAMP"
    cp "$SRC_DIR/$RSCRIPT" "$SCRIPT_DIR/$RSCRIPT"
    echo "copied $RSCRIPT -> $SCRIPT_DIR"
  else
    echo "NOTE: script folder not found ($SCRIPT_DIR) - copy $RSCRIPT there yourself"
  fi
fi

cd "$BOOK_DIR"
cp "_quarto.yml" "_quarto.yml.bak_$STAMP"
echo "kept old _quarto.yml as _quarto.yml.bak_$STAMP"

## chapters listed in _quarto.yml (lines "- name.qmd" that are not commented out)
list_chapters() { grep -E '^[[:space:]]*-[[:space:]]+[^#[:space:]]+\.qmd' _quarto.yml | sed -E 's/^[[:space:]]*-[[:space:]]+//; s/[[:space:]].*$//'; }

## 3. add the QC page after the last chapter listed, unless it is already listed
if list_chapters | grep -qx "$PAGE"; then
  echo "$PAGE already listed in _quarto.yml"
else
  last="$(list_chapters | tail -n 1)"
  awk -v last="$last" -v page="$PAGE" '
    { print }
    !done && $0 ~ "^[[:space:]]*-[[:space:]]+" last "([[:space:]]|$)" {
      match($0, /^[[:space:]]*/); printf "%s- %s\n", substr($0, 1, RLENGTH), page; done = 1 }
  ' _quarto.yml > _quarto.yml.tmp && mv _quarto.yml.tmp _quarto.yml
  echo "added $PAGE to _quarto.yml after $last"
fi

## 4. every chapter must exist in this folder
missing=0
for ch in $(list_chapters); do
  [ -f "$ch" ] && continue
  num="${ch%%_*}"
  cand=( $(ls "${num}"_*.qmd 2>/dev/null || true) )
  if [[ "$num" =~ ^[0-9]+$ ]] && [ "${#cand[@]}" -eq 1 ]; then
    awk -v old="$ch" -v new="${cand[0]}" '{ if (index($0, old) && $0 !~ /^[[:space:]]*#/) sub(old, new); print }' _quarto.yml > _quarto.yml.tmp && mv _quarto.yml.tmp _quarto.yml
    echo "corrected _quarto.yml: $ch -> ${cand[0]} (the page with number $num in this folder)"
  else
    echo "MISSING: $ch is listed in _quarto.yml but is not in $BOOK_DIR"
    missing=1
  fi
done

## 5. index.qmd row (added if missing; an older row of this script is replaced by the current text)
row="| Quality control | Flagging low-quality cells with QC 03 to QC 09, tissue section by tissue section, and removing them; QC 03 at 200 transcripts, with 100 and 50 explored | \`$RSCRIPT\` |"
if [ -f index.qmd ] && grep -q "$RSCRIPT" index.qmd && ! grep -qF "$row" index.qmd; then
  awk -v row="$row" -v rs="$RSCRIPT" '{ if (index($0, rs) && $0 ~ /^\|/) print row; else print }' index.qmd > index.qmd.tmp && mv index.qmd.tmp index.qmd
  echo "updated the Quality control row of index.qmd"
fi
if [ -f index.qmd ] && ! grep -q "$RSCRIPT" index.qmd; then
  awk -v row="$row" '
    { lines[NR] = $0; if ($0 ~ /^\|/) lastrow = NR }
    END { for (i = 1; i <= NR; i++) { print lines[i]; if (i == lastrow) print row } }
  ' index.qmd > index.qmd.tmp && mv index.qmd.tmp index.qmd
  echo "added the Quality control row to index.qmd"
fi

echo
echo "Chapters now listed in _quarto.yml:"; list_chapters | sed 's/^/  /'
if [ "$missing" -eq 1 ]; then
  echo
  echo "STOP: copy the missing page(s) into $BOOK_DIR, or remove them from _quarto.yml, then render."
  exit 1
fi
echo
echo "Ready. Render the copy in the book folder, NOT the one in $SRC_DIR:"
echo "  in RStudio: open $BOOK_DIR/$PAGE and click Render"
echo "  or in Terminal: cd \"$BOOK_DIR\" && quarto preview $PAGE"
