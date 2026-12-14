## =============================================================================
## Separate_Script5_Differential_Expression_200counts.R - differential expression between Control, TAA and AAA,
## using the cell typing of the THREE SEPARATE (independent) clusterings, one per slide
## Lives in: /Users/maryamuhabilausman/Desktop/Cosmx_analysis/Unsupervised_clustering_latest/Separate_Script5_Differential_Expression_200counts.R
## =============================================================================
## All R code of the workbook page "Separate_Control_TAA_and_AAA_200counts_Differential_Expression"
## (Separate_Control_TAA_and_AAA_200counts_Differential_Expression.qmd). Run this script first, then render the page.
##
## The same analysis as Combined_Script5_Differential_Expression_200counts.R, but every slide keeps the clusters and names
## of its OWN unsupervised InSituType run (Control_Script4 / TAA_Script4 / AAA_Script4_Unsupervised_InSituType.R):
##   - clusters:  <QC folder>/InSituType_unsupervised_allgenes/N<n>/cells_cluster.csv            (per slide)
##   - names:     the ALIGNED names of every cluster, written in this script (aligned_names, below; the same as the ct_spec of
##                the three Script4s). Each cluster is checked by its letter AND its number of cells against cells_cluster.csv,
##                so a name can only go to the cluster it was given to. Each run's Celltyping_Results/Table2_cell_types.csv is
##                compared with them (00_overview/names_check.csv): a Table 2 written before the alignment is reported, not used.
##   - counts:    the QC-filtered object each run was made from (its parameters.csv: input_rds)
## The three runs were clustered independently; their cell typings are ALIGNED (Script4 ct_spec): the same cell type, code and
## cell state mean the same in all three runs, and Table2_cell_types.csv has a column "Cell state (matched)", the name under
## which a cluster is compared with the other conditions. This script reads that matching:
##   lineage      = "Cell type (full)"      the cell type compared in PART 1  (e.g. Smooth muscle cells = all SMC clusters of a slide)
##   state_group  = "Cell state (matched)"  the cell state compared in PART 2 (e.g. Contractile SMCs = Control SMC1 canonical contractile,
##                                                                           TAA SMC1, AAA Smooth muscle cells 1; Synthetic SMCs = Control SMC4
##                                                                           activated remodeling, TAA SMC2, AAA Smooth muscle cells 2)
## It is written to label_map.csv in the results folder; edit its lineage / state_group columns and run again to change it.
##
## Every result is smiDE-filtered (smiDE::overlap_ratio_metric, ratio >= 1 removed). One sample = one patient (tissue
## section): raw counts of ALL the cells of one group (every cluster of that cell type / matched cell state) of a patient are
## summed (pseudobulk), DESeq2 design ~ condition. ALL TRANSCRIPTS: every gene measured on the panels of the conditions compared
## is tested (a gene on two panels only is still tested between those two); a gene not measured in one of them is left out of
## that comparison only (never counted as zero). Each folder: cells_used_per_cluster_per_patient.csv = the cells summed.
## PART 1  same cell type (lineage) between conditions      TAA vs Control, AAA vs Control, TAA vs AAA (log2FC = first / second)
## PART 2  same matched cell state between conditions       (every pair of slides that both have it; marked when = PART 1 cells)
## PART 3  within-condition randomisation (null check), on each slide's own cell types and cell states, tables only
##
## OUTPUT  /Volumes/Untitled 2/Celltyping_Dec/Differential_expression_14Dec/smiDE_filtered/   (same layout as the combined script)
##   label_map.csv (EDITABLE: lineage and state_group of every slide x cluster), 00_overview/, Overlap_ratio/,
##   1_Same_celltype/, 2_Same_cell_state/, 3_Within_condition_randomisation/, de_index.csv,
##   DE_results_smiDE_filtered.xlsx
##
## RUN: step by step (Cmd+Enter), or  source("Separate_Script5_Differential_Expression_200counts.R", echo = TRUE)
## Install once (if missing):
##   BiocManager::install(c("DESeq2", "edgeR", "apeglm"))
##   remotes::install_github("Nanostring-Biostats/CosMx-Analysis-Scratch-Space", subdir = "_code/smiDE", ref = "Main")
## =============================================================================

## ---- de-setup
suppressPackageStartupMessages({
  library(data.table); library(Matrix); library(ggplot2); library(DESeq2); library(yaml)
})

run_name <- "Separate_Control_TAA_and_AAA_200counts"
study    <- run_name
out_root <- Sys.getenv("DE_OUT_ROOT", "/Volumes/Untitled 2/Celltyping_Dec/Differential_expression_14Dec")   # <- change here (a new folder: the cell typings changed)
out_dir  <- file.path(out_root, "smiDE_filtered")                       # every result of this script is smiDE-filtered
de_dir   <- out_root

## the three separate runs: the N<n> folder of each finished clustering that was named (Control_Script4, TAA_Script4, AAA_Script4).
## Celltyping_Results/ is the folder beside it. input_rds = the QC-filtered object the run was made from: "auto" = the object named
## in the run's parameters.csv if it exists, else the nearest object "<qc_tag>.RDS" or "seurat_QC_filtered_removed_<qc_tag>.RDS" in a
## folder above the run (for TAA the object of the 5-section archive); or give the path by hand.
cohorts <- c("Control", "TAA", "AAA")
runs <- data.table(
  cohort    = cohorts,
  n_dir     = c("/Volumes/Untitled 2/Celltyping_Dec/Control/QC03_04_05_06_07_08_minus_one_09_200counts/Results/Control_200counts_minus08_allgenes/N8",
                "/Volumes/Untitled 2/Celltyping_Dec/TAA/QC03_04_05_06_07_08_09_200counts/_archive_5_sections_20261207_230145/Results/N14",
                "/Volumes/Untitled 2/Celltyping_Dec/AAA/QC03_04_05_06_07_08_09_200counts/Results/N14"),   # <- change here
  qc_tag    = c("QC03_04_05_06_07_08_minus_one_09_200counts", "QC03_04_05_06_07_08_09_200counts", "QC03_04_05_06_07_08_09_200counts"),
  input_rds = c("auto", "auto", "auto"))                                                        # <- or the path of the object

## the patients (one tissue section = one patient) and the three comparisons (log2FC = test / ref)
patients <- list(Control = paste0("C", 1:7),
                 TAA     = paste0("TAA", 1:6),
                 AAA     = c("AAA2", "AAA38", "AAA40", "AAA45", "AAA46", "AAA48"))
comparisons <- list(TAA_vs_Control = c(test = "TAA", ref = "Control"),
                    AAA_vs_Control = c(test = "AAA", ref = "Control"),
                    TAA_vs_AAA     = c(test = "TAA", ref = "AAA"))
sample_sheet     <- file.path(de_dir, "sample_sheet.csv")   # optional: cohort, section, patient
max_missing_frac <- 0.01   # clustered cells absent from their object: left out (with a warning) up to 1%, else the script stops

## ---- de-label-map
## the matching of the three separate cell typings is read from each run's Table2_cell_types.csv ("Cell type (full)" = PART 1,
## "Cell state (matched)" = PART 2), written by the aligned Script4s. A Table 2 without that column (an older cell typing)
## falls back to its own cell state, so only identical names are matched: rerun that slide's Script4 first.
exclude_regex  <- "^Low-quality|^Not compared"       # cell types / matched states never compared (still neighbours in the smiDE filter)
celltype_order <- c("Smooth muscle cells", "Endothelial cells", "Fibroblasts", "Pericytes", "Stromal cells", "Macrophages", "Lymphocytes",
                    "NK cells", "Neutrophils", "Plasma cells")
state_order    <- c("Contractile SMCs", "Synthetic SMCs", "Arteriolar contractile SMCs", "Mechanosensing SMCs", "Microvascular ECs",
                    "Adventitial fibroblasts", "Activated fibroblasts", "Matrix fibroblasts", "Transitional mural cells", "Pericytes",
                    "Mesenchymal stromal cells", "Tissue-resident macrophages", "Inflammatory macrophages", "Immunoregulatory macrophages",
                    "Stress-response macrophages", "T and B lymphocytes", "Cytotoxic NK cells", "Neutrophils", "Plasma cells")

## THE NAMES of every cluster of the three runs (= ct_spec of Control_Script4, TAA_Script4 and AAA_Script4, as in the figures), with the
## number of cells of each cluster in the runs they were given to (Control N8, TAA N14 of the 5-section archive, AAA N14). They are used instead of a
## Table 2 that may be out of date. If a run is clustered again (other clusters or other cell numbers), the script stops: then
## name the new clusters in its Script4, rerun its cell typing, and either update this table or set names_from <- "table2".
names_from <- "script"      # "script" = aligned_names below (checked against the clusters); "table2" = each run's Table2_cell_types.csv
aligned_names <- fread(sep = "|", colClasses = c(n_cells = "integer"), text = "
cohort|cluster|cell_type|code|cell_state|matched_state|n_cells
Control|c|Smooth muscle cells|SMC1|Canonical contractile SMCs|Contractile SMCs|445
Control|g|Smooth muscle cells|SMC2|Mechanosensing SMCs|Mechanosensing SMCs|464
Control|f|Smooth muscle cells|SMC3|Arteriolar contractile SMCs|Arteriolar contractile SMCs|422
Control|d|Smooth muscle cells|SMC4|Activated remodeling SMCs|Synthetic SMCs|5387
Control|a|Fibroblasts|Fib|Adventitial-like fibroblasts|Adventitial fibroblasts|463
Control|h|Endothelial cells|EC|Microvascular ECs|Microvascular ECs|382
Control|e|Macrophages|Mac1|Immunoregulatory macrophages|Immunoregulatory macrophages|738
Control|b|Macrophages|Mac2|Tissue-resident macrophages|Tissue-resident macrophages|809
TAA|f|Smooth muscle cells|SMC1|Contractile SMCs|Contractile SMCs|13864
TAA|k|Smooth muscle cells|SMC2|Synthetic SMCs|Synthetic SMCs|8918
TAA|i|Fibroblasts|Fib|Adventitial fibroblasts|Adventitial fibroblasts|1217
TAA|j|Fibroblasts|Fib2|Activated fibroblasts|Activated fibroblasts|4686
TAA|b|Endothelial cells|EC1|Microvascular ECs|Microvascular ECs|3209
TAA|c|Macrophages|Mac1|Inflammatory macrophages|Inflammatory macrophages|4597
TAA|d|Macrophages|Mac2|Tissue-resident macrophages|Tissue-resident macrophages|7757
TAA|a|Macrophages|Mac4|Stress-response macrophages|Stress-response macrophages|1329
TAA|g|Neutrophils|Neut|Neutrophils|Neutrophils|2750
TAA|e|NK cells|NK|Cytotoxic NK cells|Cytotoxic NK cells|1133
TAA|l|Lymphocytes|T|Naive/memory T cells|T and B lymphocytes|8194
TAA|h|Lymphocytes|B|B cells|T and B lymphocytes|8507
TAA|m|Plasma cells|Plasma|Plasma cells|Plasma cells|5225
TAA|n|Low-quality cells|LowQ|Low-quality cells|Not compared (low quality)|103
AAA|i|Smooth muscle cells|Smooth muscle cells 1|Contractile SMCs|Contractile SMCs|280
AAA|l|Smooth muscle cells|Smooth muscle cells 2|Synthetic SMCs|Synthetic SMCs|1962
AAA|e|Pericytes|Pericytes 1|Transitional mural cells|Transitional mural cells|411
AAA|k|Pericytes|Pericytes 2|Pericytes|Pericytes|5229
AAA|a|Fibroblasts|Fibroblasts 1|Matrix fibroblasts|Matrix fibroblasts|377
AAA|b|Fibroblasts|Fibroblasts 2|Adventitial fibroblasts|Adventitial fibroblasts|645
AAA|d|Stromal cells|Stromal cells|Mesenchymal stromal cells|Mesenchymal stromal cells|4919
AAA|m|Endothelial cells|Endothelial cells|Microvascular ECs|Microvascular ECs|277
AAA|c|Macrophages|Macrophages|Inflammatory macrophages|Inflammatory macrophages|7705
AAA|j|Macrophages|Myeloid cells|Tissue-resident macrophages|Tissue-resident macrophages|258
AAA|g|Lymphocytes|Lymphocytes|Naive/memory lymphocytes|T and B lymphocytes|351
AAA|n|Plasma cells|Plasma cells|Plasma cells|Plasma cells|2455
AAA|f|Low-quality cells|Low-quality cells 1|Low-quality cells 1|Not compared (low quality)|2828
AAA|h|Low-quality cells|Low-quality cells 2|Low-quality cells 2|Not compared (low quality)|3750
")
check_cluster_sizes <- TRUE   # stop when a cluster's number of cells differs from aligned_names (the names would belong to another clustering)
max_patient_share   <- 0.5    # warn when one patient holds more than this share of a condition's cells (see 00_overview/patient_balance.csv)

## DE settings (as in the combined script)
min_cells_per_sample      <- 20
min_samples_per_condition <- 3
min_samples_per_group_rnd <- 2
min_count       <- 10
min_total_count <- 15
padj_cut        <- 0.05
n_top_table     <- 20
n_dot_sig       <- 15
n_dot_ns        <- 10
dot_cap         <- 15
n_label         <- 15
dpi             <- 300
lnc_genes  <- c("LINC02398", "AC024901.1-1", "AC024901.1-2", "AC024901.1-3")
lnc_colour <- "darkgreen"
overlap_radius_mm <- 0.05
overlap_ratio_cut <- 1
recompute_overlap <- FALSE
px_size_um        <- 0.12028
rand_seed   <- 2026
n_random    <- 3
rand_size   <- c(Control = 4, TAA = 3, AAA = 3)
rand_fixed  <- list(Control = list(c("C3", "C4", "C5", "C6")))
rand_apart  <- list(AAA = c("AAA45", "AAA38"))

rna        <- "RNA"
ctrl_regex <- "^(Negative|NegPrb|Neg|SystemControl|FalseCode)"
safe_name  <- function(s) gsub("_+$", "", gsub("^_+", "", gsub("[^A-Za-z0-9+]+", "_", s)))
fmt        <- function(n) format(n, big.mark = ",", scientific = FALSE, trim = TRUE)
pick_col   <- function(nms, cands) { h <- nms[match(tolower(cands), tolower(nms))]; h <- h[!is.na(h)]; if (length(h)) h[1] else NA_character_ }
cmp_label  <- function(cmp) sub("_vs_", " vs ", cmp)
`%||%`     <- function(a, b) if (is.null(a)) b else a

need <- c("edgeR", "RANN", "smiDE", "openxlsx", "SeuratObject")
miss <- need[!vapply(need, requireNamespace, TRUE, quietly = TRUE)]
if (length(miss)) stop("not installed: ", paste(miss, collapse = ", "), " (see 'Install once' at the top)")
ov_dir <- file.path(out_dir, "Overlap_ratio"); ovw_dir <- file.path(out_dir, "00_overview")
for (d in c(out_dir, ov_dir, ovw_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)


## =============================================================================
## STEP 1: THE THREE SEPARATE RUNS - CELLS, CLUSTERS, NAMES - AND THE MATCHING OF THEIR CELL TYPES AND STATES
## =============================================================================
## ---- de-labels
runs[, ct_dir := vapply(n_dir, function(nd) { d <- file.path(dirname(nd), c("Celltyping_Results", "CellTyping_Results")); c(d[dir.exists(d)], d)[1] }, "")]
find_rds <- function(nd, tag, given) {
  if (!identical(given, "auto")) return(given)
  p <- file.path(nd, "parameters.csv")
  if (file.exists(p)) {                                       # parameters.csv: "input_rds" = "<slide>=<path>" or "<path>"
    v <- fread(p, colClasses = "character")[parameter == "input_rds", value][1]
    v <- sub("^[A-Za-z0-9_]+=", "", v)
    if (!is.na(v) && file.exists(v)) return(v)
  }
  d <- nd
  for (i in 1:5) {                                            # the nearest object in a folder above the run
    d <- dirname(d)
    hit <- file.path(d, paste0(c("seurat_QC_filtered_removed_", ""), tag, ".RDS"))
    hit <- hit[file.exists(hit)]
    if (length(hit)) return(hit[1])
  }
  NA_character_
}
runs[, input_rds := mapply(find_rds, n_dir, qc_tag, input_rds)]
print(runs[, .(cohort, n_dir, ct_dir, input_rds)])
stopifnot("an N<n> folder is missing (table above) - check runs$n_dir" = all(dir.exists(runs$n_dir)),
          "a cells_cluster.csv is missing (table above)" = all(file.exists(file.path(runs$n_dir, "cells_cluster.csv"))),
          "a Table2_cell_types.csv is missing - run STEP 4 of that slide's Script4 first (or set names_from <- \"script\")" =
            names_from == "script" || all(file.exists(file.path(runs$ct_dir, "Table2_cell_types.csv"))),
          "a QC-filtered object is missing (table above) - give its path in runs$input_rds" = all(!is.na(runs$input_rds) & file.exists(runs$input_rds)))
fwrite(runs, file.path(ovw_dir, "separate_runs_used.csv"))

read_table2 <- function(k) {                                       # a run's Table 2 as written on disk (NULL if absent)
  f <- file.path(runs[cohort == k, ct_dir], "Table2_cell_types.csv")
  if (!file.exists(f)) return(NULL)
  t2 <- fread(f, colClasses = "character")
  setnames(t2, c("Cluster", "Cell type (full)", "Cell type (code)", "Cell State"), c("cluster", "cell_type", "code", "cell_state"))
  if ("Cell state (matched)" %in% names(t2)) setnames(t2, "Cell state (matched)", "matched_state") else t2[, matched_state := NA_character_]
  t2[, .(cluster, cell_type, code, cell_state, matched_state)]
}
names_check <- list()
read_run <- function(k) {
  r  <- runs[cohort == k]
  cc <- fread(file.path(r$n_dir, "cells_cluster.csv"))
  idc <- pick_col(names(cc), c("cell_id", "cell", "cellID", "cell_ID")); scc <- pick_col(names(cc), c("section", "section_id"))
  x <- data.table(cohort = k, run_cell_id = as.character(cc[[idc]]), cluster = as.character(cc$cluster),
                  section = if (!is.na(scc)) as.character(cc[[scc]]) else NA_character_,
                  x_plot = if ("x_plot" %in% names(cc)) as.numeric(cc$x_plot) else NA_real_,
                  y_plot = if ("y_plot" %in% names(cc)) as.numeric(cc$y_plot) else NA_real_)
  n_now <- x[, .(n_cells_run = .N), by = cluster]
  t2 <- read_table2(k)
  al <- aligned_names[cohort == k, .(cluster, cell_type, code, cell_state, matched_state, n_cells_aligned = n_cells)]
  ## the check of every cluster: the clusters of this run, the aligned names, and the names of the Table 2 on disk
  chk <- merge(n_now, al, by = "cluster", all = TRUE)
  if (!is.null(t2)) chk <- merge(chk, t2[, .(cluster, table2_code = code, table2_cell_state = cell_state, table2_matched = matched_state)], by = "cluster", all.x = TRUE) else
    chk[, `:=`(table2_code = NA_character_, table2_cell_state = NA_character_, table2_matched = NA_character_)]
  chk[, `:=`(condition = k, same_size = n_cells_run %in% n_cells_aligned,
             table2_up_to_date = !is.na(table2_code) & table2_code == code & table2_cell_state == cell_state & !is.na(table2_matched) & table2_matched == matched_state)]
  names_check[[k]] <<- chk
  if (names_from == "script") {
    if (!setequal(al$cluster, n_now$cluster))
      stop(k, ": the clusters of ", file.path(r$n_dir, "cells_cluster.csv"), " (", paste(sort(n_now$cluster), collapse = " "),
           ") are not those named in aligned_names (", paste(sort(al$cluster), collapse = " "), "): this is another clustering. ",
           "Name its clusters in the Script4, rerun its cell typing, and set names_from <- \"table2\".")
    if (check_cluster_sizes && any(!chk$same_size))
      stop(k, ": the number of cells differs from aligned_names for cluster(s) ", paste(chk[same_size == FALSE, sprintf("%s (%s now, %s named)", cluster, n_cells_run, n_cells_aligned)], collapse = ", "),
           ": the names may belong to another clustering. Check the run, then update aligned_names or set check_cluster_sizes <- FALSE.")
    if (!is.null(t2) && any(!chk$table2_up_to_date))
      warning(k, ": its Table2_cell_types.csv is out of date (written before the names were aligned) for cluster(s) ",
              paste(chk[table2_up_to_date == FALSE, sprintf("%s (%s / %s -> %s / %s)", cluster, table2_code, table2_cell_state, code, cell_state)], collapse = ", "),
              ". The aligned names are used here; rerun the cell typing of ", k, "_Script4 so that its own page shows them too.", call. = FALSE, immediate. = TRUE)
    nm <- al[, .(cluster, cell_type, code, cell_state, matched_state)]
  } else {
    if (is.null(t2)) stop(k, ": no Table2_cell_types.csv")
    nm <- copy(t2)
    if (anyNA(nm$matched_state)) {
      warning(k, ": Table2_cell_types.csv has no 'Cell state (matched)' column - its own cell states are used. Rerun ", k, "_Script4 first.")
      nm[is.na(matched_state), matched_state := cell_state]
    }
    if (!setequal(nm$cluster, n_now$cluster)) stop(k, ": clusters of cells_cluster.csv differ from Table2_cell_types.csv")
  }
  x[, cell_id := fifelse(startsWith(run_cell_id, paste0(k, "_")), run_cell_id, paste0(k, "_", run_cell_id))]   # unique over the slides
  merge(x, nm, by = "cluster")
}
cells <- rbindlist(lapply(cohorts, read_run))
names_check <- rbindlist(names_check, use.names = TRUE)[, .(condition, cluster, n_cells_run, n_cells_aligned, same_size, code, cell_type, cell_state,
                                                            matched_state, table2_code, table2_cell_state, table2_matched, table2_up_to_date)]
names_check <- names_check[order(match(condition, cohorts), cluster)]
fwrite(names_check, file.path(ovw_dir, "names_check.csv"))
message("names used: ", if (names_from == "script") "aligned_names of this script (every cluster checked by letter and number of cells)" else "each run's Table 2")
print(names_check[, .(condition, cluster, n_cells_run, same_size, code, cell_state, matched_state, table2_up_to_date)], nrows = 100)
if (anyDuplicated(cells$cell_id)) stop("duplicated cell ids after adding the slide prefix")

## the label map: every slide x cluster -> lineage (PART 1) = its cell type, state_group (PART 2) = its matched cell state.
## Your edits in label_map.csv are kept, but only for a cluster whose code, cell state and matched state are still those of
## its Table 2 (an edit made for an earlier cell typing is dropped, with a message).
lmap <- cells[, .(n_cells = .N), by = .(cohort, cluster, code, cell_type, cell_state, matched_state)]
lmap[, `:=`(lineage = cell_type, state_group = matched_state)]
lmap[grepl(exclude_regex, cell_type, ignore.case = TRUE) | grepl(exclude_regex, matched_state, ignore.case = TRUE),
     `:=`(lineage = "Exclude", state_group = "Exclude")]
map_f <- file.path(out_root, "label_map.csv")
if (file.exists(map_f)) {
  old <- fread(map_f, colClasses = "character")
  if (!"matched_state" %in% names(old)) {
    message("label_map.csv was made before the cell typings were aligned - not used (it is rewritten now): ", map_f)
  } else {
    old <- old[, .(cohort, cluster, code, cell_state, matched_state, lineage_old = lineage, sg_old = state_group)]
    lmap <- merge(lmap, old, by = c("cohort", "cluster", "code", "cell_state", "matched_state"), all.x = TRUE)
    edited <- lmap[!is.na(lineage_old) & (lineage_old != lineage | sg_old != state_group)]
    lmap[!is.na(lineage_old) & nzchar(lineage_old), lineage := lineage_old]
    lmap[!is.na(sg_old) & nzchar(sg_old), state_group := sg_old]
    lmap[, c("lineage_old", "sg_old") := NULL]
    message("label_map.csv read: ", nrow(edited), " of your edits kept", if (nrow(edited)) paste0(" (", paste(edited[, paste(cohort, code)], collapse = ", "), ")") else "")
  }
}
setcolorder(lmap, c("cohort", "cluster", "code", "cell_type", "cell_state", "matched_state", "n_cells", "lineage", "state_group"))
lmap <- lmap[order(match(lineage, c(celltype_order, "Exclude")), match(state_group, state_order), match(cohort, cohorts), code)]
fwrite(lmap, map_f); fwrite(lmap, file.path(ovw_dir, "label_map_used.csv"))
message("\n==== the matching of the three separate cell typings (edit ", map_f, " and run again to change it) ====")
print(lmap[, .(cohort, cluster, code, cell_state, n_cells, lineage, state_group)], nrows = 100)
## the matched states found in more than one slide are the ones PART 2 can compare
sg_tab <- dcast(lmap[lineage != "Exclude", .(codes = paste(paste0(code, " (", cell_state, ")"), collapse = " + ")), by = .(state_group, cohort)],
                state_group ~ cohort, value.var = "codes", fill = "-")
print(sg_tab); fwrite(sg_tab, file.path(ovw_dir, "matched_states_clusters.csv"))
## a matched state must hold clusters of the same name: warn when the clusters compared carry different cell states
mix <- lmap[lineage != "Exclude", .(n_names = uniqueN(cell_state), names = paste(unique(paste0(cohort, " ", code, ": ", cell_state)), collapse = "; ")), by = state_group][n_names > 1]
if (nrow(mix)) message("matched states holding clusters of different names (check they are the same state):\n  ",
                       paste(mix[, paste0(state_group, " = ", names)], collapse = "\n  "))

cells <- merge(cells, lmap[, .(cohort, cluster, lineage, state_group)], by = c("cohort", "cluster"))
cells[, excluded := lineage == "Exclude"]
cells[, ov_label := fifelse(excluded, paste0(cohort, ":", code), lineage)]           # smiDE neighbours: other cell types
cells[, state := paste0(code, " - ", cell_state)]                                    # a slide's own cell state (PART 3)
lin_all   <- unique(cells[excluded == FALSE, lineage])
lineages  <- c(intersect(celltype_order, lin_all), sort(setdiff(lin_all, celltype_order)))
sg_all    <- unique(cells[excluded == FALSE, state_group])
state_groups <- c(intersect(state_order, sg_all), sort(setdiff(sg_all, state_order)))

## ---- de-counts
## raw counts of every slide from the QC-filtered object its run was made from; cells matched slide by slide
suppressPackageStartupMessages(library(SeuratObject))
id_forms <- function(old, slide) {
  base <- sub(paste0("^", slide, "_"), "", old)
  unique(list(old, base, paste0(slide, "_", base), paste0(slide, ":", base), paste0(base, "_", slide),
              paste0(tolower(slide), "_", base), paste0(slide, "_", old)))
}
parts <- list(); match_log <- list()
for (k in cohorts) {
  f <- runs[cohort == k, input_rds]; message("reading ", k, ": ", f)
  obj <- readRDS(f)
  nl  <- tryCatch(length(SeuratObject::Layers(obj[[rna]], search = "counts")), error = function(e) 1L)
  if (nl > 1) obj <- SeuratObject::JoinLayers(obj, assay = rna)
  m  <- SeuratObject::LayerData(obj, assay = rna, layer = "counts"); md <- obj[[]]; rm(obj); invisible(gc())
  ik <- which(cells$cohort == k)
  forms <- id_forms(colnames(m), k); hits <- vapply(forms, function(v) sum(cells$run_cell_id[ik] %in% v), 0)
  v <- forms[[which.max(hits)]]; j <- match(cells$run_cell_id[ik], v)
  match_log[[k]] <- data.table(condition = k, clustered = length(ik), in_object = ncol(m), matched = sum(!is.na(j)))
  ok <- !is.na(j)
  mm <- m[grep(ctrl_regex, rownames(m), invert = TRUE), j[ok], drop = FALSE]; colnames(mm) <- cells$cell_id[ik][ok]
  if (!inherits(mm, "dgCMatrix")) mm <- as(as(mm, "CsparseMatrix"), "dgCMatrix")
  xc <- pick_col(names(md), c("x_slide_mm", "CenterX_global_px", "x_global_px", "sdimx")); yc <- pick_col(names(md), c("y_slide_mm", "CenterY_global_px", "y_global_px", "sdimy"))
  sc <- pick_col(names(md), c("section_id", "section", "sample_id"))
  xy <- data.table(cell_id = cells$cell_id[ik][ok],
                   x = if (!is.na(xc)) as.numeric(md[[xc]][j[ok]]) else NA_real_, y = if (!is.na(yc)) as.numeric(md[[yc]][j[ok]]) else NA_real_,
                   section_obj = if (!is.na(sc)) as.character(md[[sc]][j[ok]]) else NA_character_)
  parts[[k]] <- list(m = mm, xy = xy); rm(m, md); invisible(gc())
}
match_log <- rbindlist(match_log)[, not_found := clustered - matched]
print(match_log); fwrite(match_log, file.path(ovw_dir, "cells_matched_to_objects.csv"))
xy <- rbindlist(lapply(parts, `[[`, "xy"))
miss_cells <- cells[!cell_id %in% xy$cell_id]
if (nrow(miss_cells)) {
  fwrite(miss_cells[, .(cell_id, cohort, section, cluster, code)], file.path(ovw_dir, "clustered_cells_not_in_objects.csv"))
  print(dcast(miss_cells[, .N, by = .(cohort, code)], code ~ cohort, value.var = "N", fill = 0))
  if (nrow(miss_cells) / nrow(cells) > max_missing_frac) stop(fmt(nrow(miss_cells)), " clustered cells are not in their objects - wrong objects?")
  warning(fmt(nrow(miss_cells)), " clustered cells are not in their objects and are left out (00_overview/clustered_cells_not_in_objects.csv)")
}
cells <- merge(cells[cell_id %in% xy$cell_id], xy, by = "cell_id")
## ALL transcripts: the genes of every panel (union). A gene missing from a panel gets empty rows for that slide's cells, and
## on_panel[gene, slide] = FALSE says it was not measured there: each comparison uses only the genes measured in all its slides.
panel_genes <- lapply(parts, function(p) rownames(p$m))
genes  <- Reduce(union, panel_genes)
on_panel <- vapply(cohorts, function(k) genes %in% panel_genes[[k]], logical(length(genes))); rownames(on_panel) <- genes
pad <- function(m) { miss <- setdiff(genes, rownames(m))
  if (length(miss)) m <- rbind(m, Matrix::sparseMatrix(i = integer(0), j = integer(0), x = numeric(0), dims = c(length(miss), ncol(m)),
                                                       dimnames = list(miss, colnames(m))))
  m[genes, , drop = FALSE] }
counts <- do.call(cbind, lapply(parts, function(p) pad(p$m))); rm(parts); invisible(gc())
measured_in <- function(conds) genes[rowSums(on_panel[, unique(conds), drop = FALSE]) == length(unique(conds))]
gp <- data.table(panel = c(cohorts, "Control & TAA", "Control & AAA", "TAA & AAA", "all three"),
                 n_genes = c(colSums(on_panel), length(measured_in(c("Control", "TAA"))), length(measured_in(c("Control", "AAA"))),
                             length(measured_in(c("TAA", "AAA"))), length(measured_in(cohorts))))
fwrite(gp, file.path(ovw_dir, "genes_per_panel.csv"))
fwrite(data.table(gene = genes, on_panel)[rowSums(on_panel) < length(cohorts)], file.path(ovw_dir, "genes_not_on_every_panel.csv"))
print(gp)
counts <- counts[, cells$cell_id]
stopifnot("counts are not integers - RAW counts needed" = all(counts@x == round(counts@x)))
cells[is.na(x) | is.na(y), `:=`(x = x_plot, y = y_plot)]
## the tissue section of each cell: cells_cluster.csv against the object. Each section of one should be one section of the other.
sec_chk <- cells[, .N, by = .(condition = cohort, section_clusters = section, section_object = section_obj)][order(match(condition, cohorts), section_clusters)]
fwrite(sec_chk, file.path(ovw_dir, "section_check.csv"))
bad_sec <- sec_chk[!is.na(section_clusters) & !is.na(section_object), .(n_obj = uniqueN(section_object)), by = .(condition, section_clusters)][n_obj > 1]
bad_obj <- sec_chk[!is.na(section_clusters) & !is.na(section_object), .(n_cl = uniqueN(section_clusters)), by = .(condition, section_object)][n_cl > 1]
if (nrow(bad_sec) || nrow(bad_obj))
  warning("the tissue sections of cells_cluster.csv and of the QC object do not match one to one (00_overview/section_check.csv): ",
          "the patients may be wrong.", call. = FALSE, immediate. = TRUE)
cells[is.na(section), section := section_obj]
message(fmt(nrow(counts)), " genes on the three panels together (control probes removed; ", fmt(length(measured_in(cohorts))),
        " on all three) x ", fmt(ncol(counts)), " cells")
lnc_tab <- data.table(lncRNA = lnc_genes, on_panel = lnc_genes %in% rownames(counts))
for (k in cohorts) set(lnc_tab, j = paste0("on_", k, "_panel"), value = lnc_genes %in% panel_genes[[k]])
lnc_on  <- lnc_tab[on_panel == TRUE, lncRNA]
fwrite(lnc_tab, file.path(ovw_dir, "lncRNAs_of_interest_on_panel.csv"))

## ---- de-patients
## the patient of every cell, from its tissue section ("C3", "Control | C3", "Control_C3", "C03" all name C3)
id_regex <- function(p) {
  x <- regmatches(p, regexec("^([A-Za-z]+)([0-9]+)$", p))[[1]]
  paste0("(^|[^A-Za-z0-9])", if (length(x) == 3) paste0(x[2], "[ _.-]?0*", x[3]) else p, "($|[^0-9])")
}
map_to_patient <- function(vals, ids) {
  u <- unique(vals)
  h <- vapply(u, function(v) { p <- ids[vapply(ids, function(i) grepl(id_regex(i), v, ignore.case = TRUE, perl = TRUE), TRUE)]
    if (length(p) == 1) p else if (length(p) > 1) "<ambiguous>" else NA_character_ }, "")
  unname(h[match(vals, u)])
}
if (file.exists(sample_sheet)) {
  ss <- fread(sample_sheet, colClasses = "character")
  stopifnot("sample_sheet.csv needs columns cohort, section, patient" = all(c("cohort", "section", "patient") %in% names(ss)))
  cells[, patient := ss$patient[match(paste(cohort, section), paste(ss$cohort, ss$section))]]
  message("patients read from ", sample_sheet)
} else {
  cells[, patient := NA_character_]
  for (k in cohorts) cells[cohort == k, patient := map_to_patient(section, patients[[k]])]
  ## sections named by number ("TAA_S1_sec03"): section k = patient <condition>k, when that patient is listed
  ## (TAA: sec01 = TAA1 ... sec06 = TAA6, as in the within-cohort DE script, where removing sec01 removed TAA1)
  cells[is.na(patient) & grepl("sec[ _.-]?0*[0-9]+$", section, ignore.case = TRUE),
        patient := paste0(cohort, as.integer(sub("^.*sec[ _.-]?0*([0-9]+)$", "\\1", section, ignore.case = TRUE)))]
  cells[!is.na(patient) & !mapply(function(p, k) p %in% patients[[k]], patient, cohort), patient := NA_character_]
}
message("tissue section -> patient:"); print(unique(cells[, .(condition = cohort, section, patient)])[order(match(condition, cohorts), patient)])
sp <- cells[, .(n_cells = .N), by = .(cohort, section, patient)]
sp[, ok := !is.na(patient) & patient != "<ambiguous>" & mapply(function(p, k) p %in% patients[[k]], patient, cohort)]
if (any(!sp$ok)) {
  fwrite(sp[, .(cohort, section, n_cells, patient)], file.path(de_dir, "sample_sheet_TEMPLATE.csv"))
  stop("the tissue sections ", paste(sp[ok == FALSE, paste0(cohort, ": ", section)], collapse = ", "), " name no listed patient.\n",
       "Fill in the 'patient' column of ", file.path(de_dir, "sample_sheet_TEMPLATE.csv"), ", save it as sample_sheet.csv, and run again.")
}
pt_tab <- cells[, .(sections = paste(unique(section), collapse = ", "), n_cells = .N,
                    n_cells_compared = sum(!excluded)), by = .(condition = cohort, patient)]
pt_tab <- pt_tab[order(match(condition, cohorts), match(patient, unlist(patients)))]
print(pt_tab)
missing_p <- setdiff(unlist(patients), pt_tab$patient)
if (length(missing_p)) warning("patients listed but not found: ", paste(missing_p, collapse = ", "))
fwrite(pt_tab, file.path(ovw_dir, "patients.csv"))
## how the cells of each condition are shared among its patients: one patient holding most cells leaves the others with too few
bal <- pt_tab[, .(patient, n_cells_compared, share = round(n_cells_compared / sum(n_cells_compared), 3)), by = condition]
fwrite(bal, file.path(ovw_dir, "patient_balance.csv"))
if (nrow(bal[share > max_patient_share]))
  warning("one patient holds most cells of its condition: ", paste(bal[share > max_patient_share, sprintf("%s %s (%.0f%% of %s cells)", condition, patient, 100 * share, condition)], collapse = "; "),
          ". The other patients of that condition then rarely reach ", min_cells_per_sample, " cells of a group, so many comparisons with it cannot be tested. ",
          "Check 00_overview/section_check.csv that the sections are right.", call. = FALSE, immediate. = TRUE)
cell_patient <- setNames(cells$patient, cells$cell_id)
cell_cohort  <- setNames(cells$cohort, cells$cell_id)

## ---- de-celltypes-found
## the cell types and matched cell states of each slide, and in how many patients there are enough cells of them
ct_found <- dcast(cells[excluded == FALSE, .(clusters = paste(sort(unique(code)), collapse = " + "), n = .N), by = .(lineage, cohort)][
  , cell := paste0(clusters, " (", fmt(n), ")")], lineage ~ cohort, value.var = "cell", fill = "-")
for (k in cohorts) if (!k %in% names(ct_found)) ct_found[, (k) := "-"]
ct_found <- ct_found[order(match(lineage, lineages)), c("lineage", cohorts), with = FALSE]
fwrite(ct_found, file.path(ovw_dir, "celltypes_per_condition.csv"))
sg_found <- dcast(cells[excluded == FALSE, .(clusters = paste(sort(unique(code)), collapse = " + "), n = .N), by = .(lineage, state_group, cohort)][
  , cell := paste0(clusters, " (", fmt(n), ")")], lineage + state_group ~ cohort, value.var = "cell", fill = "-")
for (k in cohorts) if (!k %in% names(sg_found)) sg_found[, (k) := "-"]
sg_found <- sg_found[order(match(state_group, state_groups)), c("lineage", "state_group", cohorts), with = FALSE]
fwrite(sg_found, file.path(ovw_dir, "cellstates_per_condition.csv"))
print(ct_found); print(sg_found)
per_pat <- rbind(cells[excluded == FALSE, .(level = "cell type", group = lineage, cohort, patient)],
                 cells[excluded == FALSE, .(level = "cell state", group = state_group, cohort, patient)])[, .N, by = .(level, group, cohort, patient)]
fwrite(dcast(per_pat, level + group ~ patient, value.var = "N", fill = 0), file.path(ovw_dir, "cells_per_group_per_patient.csv"))
enough <- per_pat[N >= min_cells_per_sample, .(n = .N), by = .(level, group, cohort)]
enough <- dcast(enough, level + group ~ cohort, value.var = "n", fill = 0)
enough <- merge(rbind(data.table(level = "cell type", group = lineages), data.table(level = "cell state", group = state_groups)),
                enough, by = c("level", "group"), all.x = TRUE, sort = FALSE)
for (k in cohorts) { if (!k %in% names(enough)) enough[, (k) := 0L]; enough[is.na(get(k)), (k) := 0L] }
## a matched cell state that is the whole of its cell type in both slides holds the same cells as PART 1 (tested, and marked)
same_as_p1 <- function(g, ks) {
  dt <- cells[excluded == FALSE & state_group == g & cohort %in% ks]; lin <- unique(dt$lineage)
  length(lin) == 1 && setequal(cells[excluded == FALSE & lineage == lin & cohort %in% ks, cell_id], dt$cell_id)
}
present <- function(lvl, g, k)nrow(cells[cohort == k & excluded == FALSE & (if (lvl == "cell type") lineage else state_group) == g]) > 0
for (cmp in names(comparisons)) { t_ <- comparisons[[cmp]][["test"]]; r_ <- comparisons[[cmp]][["ref"]]
  enough[, (cmp) := mapply(function(l, g, nt, nr) if (!present(l, g, t_) || !present(l, g, r_)) "not in both" else
    if (!(nt >= min_samples_per_condition && nr >= min_samples_per_condition)) "too few patients" else
    if (l == "cell state" && same_as_p1(g, c(t_, r_))) "tested (same cells as Part 1)" else "tested", level, group, get(t_), get(r_))] }
## the comparison plan: every matched cell state (and cell type), the slides that have it, and the comparisons made with it
plan <- enough[, .(level, group, slides = mapply(function(l, g) paste(cohorts[vapply(cohorts, function(k) present(l, g, k), TRUE)], collapse = ", "), level, group),
                   TAA_vs_Control, AAA_vs_Control, TAA_vs_AAA)]
fwrite(plan, file.path(ovw_dir, "comparison_plan.csv"))
fwrite(enough, file.path(ovw_dir, "patients_with_enough_cells.csv"))
print(enough)


## =============================================================================
## STEP 2: THE smiDE SEGMENTATION-ERROR FILTER (overlap ratio per condition, neighbours = other cell types)
## =============================================================================
## ---- de-overlap
run_overlap <- function(tag) {
  f <- file.path(ov_dir, paste0("overlap_", tag, "_r", overlap_radius_mm, "mm.RDS"))
  x <- cells[cohort == tag, .(cell_id, lab = ov_label, section, x, y)]
  lab_now <- setNames(x$lab, x$cell_id)
  if (file.exists(f) && !recompute_overlap) {
    z <- readRDS(f)
    if (identical(z$labels, lab_now) && identical(z$genes, panel_genes[[tag]])) { message("  reading ", basename(f)); return(z$res) }
    message("  ", basename(f), " was made with other labels - computed again")
  }
  if (anyNA(x$x) || anyNA(x$y)) stop(tag, ": cells without x / y coordinates")
  s0 <- x[, .N, by = section][which.max(N), section]
  nn <- median(RANN::nn2(as.matrix(x[section == s0, .(x, y)]), k = 2)$nn.dists[, 2])
  to_mm <- if (nn < 0.1) 1 else if (nn < 30) 1e-3 else px_size_um * 1e-3          # mm, um or pixels
  message(tag, ": nearest-cell distance ", signif(nn * to_mm * 1000, 3), " um")
  if (nn * to_mm * 1000 < 3 || nn * to_mm * 1000 > 50) warning(tag, ": nearest-cell distance looks wrong")
  sec <- sort(unique(x$section)); x[, `:=`(xm = x * to_mm, ym = y * to_mm)]
  gap <- max(x[, diff(range(xm)), by = section]$V1) + 10 * overlap_radius_mm      # sections side by side, never neighbours
  x[, sdimx := xm - min(xm) + (match(section, sec) - 1) * gap, by = section][, sdimy := ym - min(ym), by = section]
  mm <- counts[panel_genes[[tag]], x$cell_id, drop = FALSE]                    # this slide's own panel
  nf <- mean(Matrix::colSums(mm)) / pmax(Matrix::colSums(mm), 1); mm@x <- mm@x * rep(nf, diff(mm@p))
  mdd <- data.frame(cell_id = x$cell_id, ov_celltype = x$lab, sdimx = x$sdimx, sdimy = x$sdimy, stringsAsFactors = FALSE)
  message("  smiDE::overlap_ratio_metric ", tag, " (", fmt(nrow(mdd)), " cells) ... can take a while")
  res <- as.data.table(smiDE::overlap_ratio_metric(assay_matrix = mm, metadata = mdd, cellid_col = "cell_id",
                                                   cluster_col = "ov_celltype", sdimx_col = "sdimx", sdimy_col = "sdimy",
                                                   radius = overlap_radius_mm))
  setnames(res, "ov_celltype", "label")
  saveRDS(list(res = res, labels = lab_now, genes = panel_genes[[tag]]), f); fwrite(res, sub("\\.RDS$", ".csv", f))
  res
}
ov <- setNames(lapply(cohorts, run_overlap), cohorts)
ov_sum <- rbindlist(lapply(cohorts, function(k) ov[[k]][, .(condition = k, pct_genes_safe = round(100 * mean(is.finite(as.numeric(ratio)) &
                                                          as.numeric(ratio) < overlap_ratio_cut), 1)), by = label]))
fwrite(dcast(ov_sum, label ~ condition, value.var = "pct_genes_safe"), file.path(ovw_dir, "smiDE_pct_genes_safe_per_celltype.csv"))

## a gene is kept when its overlap ratio is < 1 for this cell type in EVERY condition of the comparison
gene_filter <- function(lab, conds) {
  g <- data.table(gene = rownames(counts))
  for (k in conds) {
    r <- ov[[k]][label %in% lab, .(target, ratio = as.numeric(ratio))]
    r[!is.finite(ratio), ratio := Inf]; r <- r[, .(ratio = max(ratio)), by = target]
    set(g, j = paste0("overlap_ratio_", k), value = r$ratio[match(g$gene, r$target)])
  }
  risk <- Reduce(`|`, lapply(paste0("overlap_ratio_", conds), function(cn) is.na(g[[cn]]) | g[[cn]] >= overlap_ratio_cut))
  g[, overlap_safe := !risk][]
}


## =============================================================================
## STEP 3: ONE PSEUDOBULK DESeq2 COMPARISON, ITS VOLCANO PLOT, DOT PLOT AND TABLES
## =============================================================================
## ---- de-volcano
volcano <- function(tab, ttl, sub0, test_lab, ref_lab, f) {
  d <- copy(tab)[!is.na(pvalue)]; up <- paste("Higher in", test_lab); dn <- paste("Lower in", test_lab)
  d[, grp := fifelse(!is.na(padj) & padj < padj_cut & log2FoldChange > 0, up,
                     fifelse(!is.na(padj) & padj < padj_cut & log2FoldChange < 0, dn, "not significant"))]
  d[, nlp := -log10(pmax(pvalue, 1e-300))]
  lnc_d <- d[gene %in% lnc_on]
  lab <- head(d[grp != "not significant" & !gene %in% lnc_on][order(padj)], n_label)
  if (!nrow(lab)) lab <- head(d[!gene %in% lnc_on][order(pvalue)], 5)          # nothing significant: the 5 smallest p-values
  lnc_txt <- if (nrow(lnc_d)) paste0("\nlncRNA probes (green circles): ",
                                     paste0(lnc_d$gene, " (padj ", signif(lnc_d$padj, 2), ")", collapse = ", ")) else "\nlncRNA probes: none tested here"
  p <- ggplot(d, aes(log2FoldChange, nlp, colour = grp)) + geom_point(size = 1.3, alpha = 0.75, shape = 16) +
    scale_colour_manual(values = setNames(c("firebrick", "navy", "grey70"), c(up, dn, "not significant")),
                        breaks = c(up, dn, "not significant"), name = NULL, drop = FALSE) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
    labs(title = ttl, subtitle = paste0(sub0, "\npadj < ", padj_cut, ": ", sum(d$grp == up), " higher, ", sum(d$grp == dn), " lower in ",
                                        test_lab, " | smiDE segmentation-safe genes only", lnc_txt),
         x = paste0("log2 fold change (", test_lab, " / ", ref_lab, ")"), y = "-log10 p-value") +
    theme_classic(base_size = 12) + theme(plot.title = element_text(face = "bold"), legend.text = element_text(face = "bold"),
                                          plot.subtitle = element_text(size = 9), legend.position = "bottom")
  if (nrow(lnc_d)) p <- p + geom_point(data = lnc_d, shape = 21, size = 3.4, stroke = 1.2, colour = lnc_colour, fill = NA)
  rep_ok <- requireNamespace("ggrepel", quietly = TRUE)
  txt <- function(dd, col) if (rep_ok)
    ggrepel::geom_text_repel(data = dd, aes(label = gene), fontface = "bold", size = 3.2, colour = col,
                             max.overlaps = Inf, min.segment.length = 0, seed = 42) else
    geom_text(data = dd, aes(label = gene), fontface = "bold", size = 3.2, colour = col, vjust = -0.6)
  p <- p + txt(lab, "black")
  if (nrow(lnc_d)) p <- p + txt(lnc_d, lnc_colour)
  ggsave(f, p, width = 8.5, height = 8, dpi = dpi, device = "tiff", compression = "lzw", bg = "white")
}

## ---- de-dotplot
## one row per patient (grouped by condition), one column per gene: the genes that differ, then the lncRNAs of interest
dot_plot_de <- function(sel, tab, st, test_lab, ref_lab, ttl, f) {
  sig <- tab[!is.na(padj) & padj < padj_cut & !lncRNA_of_interest]
  if (nrow(sig)) {
    up <- head(sig[log2FoldChange > 0][order(padj)], n_dot_sig)$gene; dn <- head(sig[log2FoldChange < 0][order(padj)], n_dot_sig)$gene
    kind <- paste0("significant genes (padj < ", padj_cut, "; up to ", n_dot_sig, " per direction)")
  } else {
    ns <- tab[!lncRNA_of_interest & !is.na(pvalue)]
    up <- head(ns[log2FoldChange > 0][order(pvalue)], n_dot_ns)$gene; dn <- head(ns[log2FoldChange < 0][order(pvalue)], n_dot_ns)$gene
    kind <- paste0("no significant gene: the ", n_dot_ns, " smallest p-values per direction (none significant)")
  }
  G <- rbind(if (length(up)) data.table(gene = up, block = paste("higher in", test_lab)),
             if (length(dn)) data.table(gene = dn, block = paste("lower in", test_lab)),
             if (length(lnc_m <- intersect(lnc_on, measured_in(cell_cohort[sel])))) data.table(gene = lnc_m, block = "lncRNA probes"))
  if (is.null(G) || !nrow(G)) return(invisible(NULL))
  G[, x := seq_len(.N)]
  keep_s <- st[included == TRUE, patient]; sel <- sel[cell_patient[sel] %in% keep_s]
  fp  <- factor(cell_patient[sel], levels = keep_s)
  A   <- t(Matrix::fac2sparse(fp))                                               # cells x patients
  lib <- Matrix::colSums(counts[, sel, drop = FALSE])
  mx  <- counts[G$gene, sel, drop = FALSE]
  b   <- mx; b@x[] <- 1
  mx@x <- log1p(mx@x * rep(1e4 / pmax(lib, 1), diff(mx@p)))                     # log-normalised (10,000 per cell)
  ncell <- as.numeric(table(fp))
  avg <- sweep(as.matrix(mx %*% A), 2, ncell, "/"); pct <- 100 * sweep(as.matrix(b %*% A), 2, ncell, "/")
  z <- t(scale(t(avg))); z[is.na(z)] <- 0
  cond <- st[match(keep_s, patient), condition]
  rowlab <- setNames(sprintf("%s | %s (n = %s)", cond, keep_s, fmt(ncell)), keep_s)
  ord <- c(keep_s[cond == ref_lab], keep_s[cond == test_lab])                    # reference at the bottom, test on top
  d <- data.table(gene = rep(G$gene, ncol(avg)), x = rep(G$x, ncol(avg)), patient = rep(colnames(avg), each = nrow(avg)),
                  mean_lognorm = round(as.vector(avg), 4), z = round(as.vector(z), 3), pct = round(as.vector(pct), 2))
  d[, row := factor(rowlab[patient], levels = rowlab[ord])]
  fwrite(d[, .(gene, patient, condition = cond[match(patient, keep_s)], mean_lognorm, z, pct)], sub("\\.tiff$", "_values.csv", f))
  K <- length(ord); n_ref <- sum(cond == ref_lab)
  r <- rle(G$block); e <- cumsum(r$lengths); s <- e - r$lengths + 1
  xcol <- ifelse(G$gene %in% lnc_on, lnc_colour, "black")
  p <- ggplot(d, aes(x, row)) +
    geom_point(aes(size = pmin(pct, dot_cap), colour = pmax(pmin(z, 2.5), -2.5))) +
    scale_radius(range = c(0, 6), limits = c(0, dot_cap), name = paste0("Percent expressed\n(>= ", dot_cap, "% = max size)")) +
    scale_colour_gradient2(low = "#2166AC", mid = "#D9D9D9", high = "#B2182B", midpoint = 0, limits = c(-2.5, 2.5),
                           name = "Average expression\n(scaled z across patients)") +
    scale_x_continuous(breaks = G$x, labels = G$gene, expand = expansion(add = 0.6)) +
    annotate("text", x = (s + e) / 2, y = K + 0.9, label = r$values, fontface = "bold", size = 3.4, vjust = 0,
             colour = ifelse(r$values == "lncRNA probes", lnc_colour, "black")) +
    geom_vline(xintercept = head(e, -1) + 0.5, linetype = "dashed", linewidth = 0.6) +
    geom_hline(yintercept = n_ref + 0.5, linetype = "dotted", colour = "grey40") +
    coord_cartesian(ylim = c(0.5, K + 1.7), clip = "off") +
    labs(title = ttl, subtitle = kind, x = NULL, y = NULL) + theme_classic(base_size = 12) +
    theme(axis.text.x = suppressWarnings(element_text(angle = 90, hjust = 1, vjust = 0.5, size = 9, colour = xcol, face = "bold")),
          axis.text.y = element_text(face = "bold", size = 9), plot.title = element_text(face = "bold"),
          plot.subtitle = element_text(size = 9), plot.margin = margin(25, 10, 10, 10))
  suppressWarnings(ggsave(f, p, width = max(9, 0.28 * nrow(G) + 7), height = max(5, 0.35 * K + 3.5), dpi = dpi,
                          device = "tiff", compression = "lzw", bg = "white", limitsize = FALSE))
}

## ---- de-run
## the cells summed in one comparison: every cluster of the group, per patient (written in each comparison folder)
cells_used <- function(sel, st, odir) {
  d <- cells[match(sel, cell_id), .N, by = .(condition = cohort, cluster, code, cell_state, patient)]
  w <- dcast(d, condition + cluster + code + cell_state ~ patient, value.var = "N", fill = 0)
  w[, all_patients := rowSums(.SD), .SDcols = setdiff(names(w), c("condition", "cluster", "code", "cell_state"))]
  inc <- st[included == TRUE, patient]
  w[, in_DE := rowSums(.SD), .SDcols = intersect(inc, names(w))]                # cells of the patients that reach min_cells_per_sample
  fwrite(w[order(match(condition, cohorts), code)], file.path(odir, "cells_used_per_cluster_per_patient.csv"))
}
## sel = cells of the group in both conditions; cond_of = condition label of every cell; pats = patients of each side
run_de <- function(sel, cond_of, test_lab, ref_lab, test_tag, ref_tag, pats, odir, what, gfilt, min_samples, info, plots = TRUE) {
  dir.create(odir, recursive = TRUE, showWarnings = FALSE)
  unlink(list.files(odir, full.names = TRUE))                                  # a folder holds one run only
  st <- rbind(data.table(condition = test_lab, patient = pats$test), data.table(condition = ref_lab, patient = pats$ref))
  st[, n_cells := as.integer(table(factor(cell_patient[sel], levels = patient))[patient])]
  st[is.na(n_cells), n_cells := 0L][, included := n_cells >= min_cells_per_sample]
  fwrite(st, file.path(odir, "samples.csv")); cells_used(sel, st, odir)
  g_meas <- measured_in(cell_cohort[sel])                                         # genes on the panel of every slide compared
  n_t <- st[included == TRUE & condition == test_lab, .N]; n_r <- st[included == TRUE & condition == ref_lab, .N]
  out <- cbind(info, data.table(test = test_lab, ref = ref_lab, test_tag = test_tag, ref_tag = ref_tag,
                                n_patients_test = n_t, n_patients_ref = n_r,
                                n_cells_test = sum(st[condition == test_lab]$n_cells), n_cells_ref = sum(st[condition == ref_lab]$n_cells),
                                n_genes_panel = length(g_meas), n_removed_smiDE = NA_integer_, n_removed_low_expr = NA_integer_,
                                n_genes_tested = NA_integer_, n_significant = NA_integer_, n_up = NA_integer_, n_down = NA_integer_,
                                lnc_tested = NA_character_, lnc_significant = NA_character_, status = NA_character_, dir = odir))
  skip <- function(why) {
    writeLines(c(why, "", paste0("cells of this group per patient (", min_cells_per_sample, " needed in >= ", min_samples,
                                 " patients on EACH side):"), capture.output(print(st))), file.path(odir, "SKIPPED_why.txt"))
    message("  ", why); out[, status := why][]
  }
  if (n_t < min_samples || n_r < min_samples)
    return(skip(sprintf("not tested: %d %s and %d %s patients have >= %d cells (>= %d needed on each side)",
                        n_t, test_tag, n_r, ref_tag, min_cells_per_sample, min_samples)))
  keep_s <- st[included == TRUE, patient]; sel <- sel[cell_patient[sel] %in% keep_s]
  f  <- factor(cell_patient[sel], levels = keep_s)
  pb <- as.matrix(counts[, sel, drop = FALSE] %*% t(Matrix::fac2sparse(f))); colnames(pb) <- keep_s; storage.mode(pb) <- "integer"
  fwrite(data.table(gene = rownames(pb), pb), file.path(odir, "pseudobulk_raw_counts.csv"))
  is_t <- st[match(keep_s, patient), condition] == test_lab
  coldata <- data.frame(condition = factor(ifelse(is_t, "test", "ref"), levels = c("ref", "test")),
                        n_cells = st[match(keep_s, patient), n_cells], row.names = keep_s)
  ## gene filters: smiDE overlap ratio, then low expression
  meas_g <- rownames(pb) %in% g_meas                                            # 0) measured on the panel of every slide compared
  safe_g <- gfilt$overlap_safe[match(rownames(pb), gfilt$gene)]; safe_g[is.na(safe_g)] <- FALSE
  expr_g <- edgeR::filterByExpr(pb[meas_g, , drop = FALSE], group = coldata$condition, lib.size = colSums(pb), min.count = min_count,
                                min.total.count = min_total_count)
  expr_g <- replace(logical(nrow(pb)), which(meas_g), expr_g)
  keep_g <- meas_g & safe_g & expr_g
  gf <- copy(gfilt)[match(rownames(pb), gene)]
  gf[, `:=`(measured = meas_g, expressed = expr_g, tested = keep_g,
            reason = fifelse(!meas_g, "not on the panel of every slide compared",
                     fifelse(keep_g, "tested", fifelse(!safe_g & !expr_g, "smiDE overlap ratio >= 1 and low expression",
                                                       fifelse(!safe_g, "smiDE overlap ratio >= 1 (segmentation risk)", "low expression")))))]
  fwrite(gf, file.path(odir, "gene_filters.csv"))
  out[, `:=`(n_removed_smiDE = sum(meas_g & !safe_g), n_removed_low_expr = sum(meas_g & safe_g & !expr_g))]
  if (sum(keep_g) < 10) return(skip("not tested: fewer than 10 genes left after the smiDE and expression filters"))
  ## DESeq2: design ~ condition, Wald test, Benjamini-Hochberg padj
  dds0 <- DESeqDataSetFromMatrix(pb[keep_g, , drop = FALSE], coldata, design = ~ condition)
  ## default fit; if it fails: poscounts size factors; then a constant dispersion trend (fitType "mean")
  fit_ <- function(d, ...) tryCatch(suppressWarnings(DESeq(d, quiet = TRUE, ...)), error = function(e) e)
  dds <- fit_(dds0); fit_used <- "default"
  if (inherits(dds, "error")) { dds <- fit_(estimateSizeFactors(dds0, type = "poscounts")); fit_used <- "poscounts size factors" }
  if (inherits(dds, "error")) { dds <- fit_(estimateSizeFactors(dds0, type = "poscounts"), fitType = "mean"); fit_used <- "poscounts size factors, fitType mean" }
  if (inherits(dds, "error")) return(skip(paste0("not tested: DESeq2 could not fit these samples (", conditionMessage(dds), ")")))
  if (fit_used != "default") message("  DESeq2 fit: ", fit_used)
  res <- DESeq2::results(dds, contrast = c("condition", "test", "ref"), alpha = padj_cut)
  tab <- data.table(gene = rownames(res), as.data.frame(res))
  if (requireNamespace("apeglm", quietly = TRUE)) {
    sh <- tryCatch(suppressMessages(lfcShrink(dds, coef = "condition_test_vs_ref", type = "apeglm", quiet = TRUE)), error = function(e) NULL)
    if (!is.null(sh)) tab[, log2FC_shrunk_apeglm := sh$log2FoldChange[match(gene, rownames(sh))]]
  }
  nrm <- counts(dds, normalized = TRUE)
  c_t <- sel[cond_of[sel] == test_lab]; c_r <- sel[cond_of[sel] == ref_lab]
  tab[, (paste0("mean_norm_", test_tag)) := rowMeans(nrm[gene, is_t, drop = FALSE])]
  tab[, (paste0("mean_norm_", ref_tag))  := rowMeans(nrm[gene, !is_t, drop = FALSE])]
  tab[, (paste0("pct_cells_", test_tag)) := round(100 * Matrix::rowMeans(counts[gene, c_t, drop = FALSE] > 0), 2)]
  tab[, (paste0("pct_cells_", ref_tag))  := round(100 * Matrix::rowMeans(counts[gene, c_r, drop = FALSE] > 0), 2)]
  for (cn in grep("^overlap_ratio_", names(gfilt), value = TRUE)) tab[, (cn) := round(gfilt[[cn]][match(gene, gfilt$gene)], 3)]
  up_nm <- paste0("higher_in_", test_tag); dn_nm <- paste0("lower_in_", test_tag)
  tab[, direction := fifelse(!is.na(padj) & padj < padj_cut & log2FoldChange > 0, up_nm,
                             fifelse(!is.na(padj) & padj < padj_cut & log2FoldChange < 0, dn_nm, "not significant"))]
  tab[, comparison := paste0(what, ": ", test_lab, " vs ", ref_lab)]
  tab[, lncRNA_of_interest := gene %in% lnc_on]
  setcolorder(tab, c("gene", "lncRNA_of_interest"))
  setorder(tab, padj, pvalue, na.last = TRUE)
  sig <- tab[!is.na(padj) & padj < padj_cut]
  ## the table shown on the page: every significant gene, or (none significant) the top 20 higher and top 20 lower by p-value
  shown <- if (nrow(sig)) copy(sig)[, shown_because := paste0("significant (padj < ", padj_cut, ")")] else {
    ns <- tab[!is.na(pvalue)]
    rbind(head(ns[log2FoldChange > 0][order(pvalue)], n_top_table)[, shown_because := paste0("top ", n_top_table, " higher in ", test_tag, " by p-value (not significant)")],
          head(ns[log2FoldChange < 0][order(pvalue)], n_top_table)[, shown_because := paste0("top ", n_top_table, " lower in ", test_tag, " by p-value (not significant)")])
  }
  ## the lncRNAs of interest in this comparison: tested (result) or removed (why)
  lnc_res <- merge(data.table(gene = lnc_on), gf[, .(gene, reason)], by = "gene", all.x = TRUE)
  lnc_res <- merge(lnc_res, tab[, .(gene, baseMean, log2FoldChange, lfcSE, pvalue, padj, direction)], by = "gene", all.x = TRUE)
  lnc_res[is.na(reason), reason := "not on panel"]
  lnc_res[, significant := !is.na(padj) & padj < padj_cut]
  fwrite(lnc_res, file.path(odir, "lncRNAs_of_interest.csv"))
  fwrite(tab, file.path(odir, "all_genes.csv")); fwrite(sig, file.path(odir, "significant.csv")); fwrite(shown, file.path(odir, "table_shown.csv"))
  fwrite(data.table(gene = rownames(nrm), round(nrm, 3)), file.path(odir, "normalised_counts.csv"))
  saveRDS(dds, file.path(odir, "dds.RDS"))
  if (plots) {
    ttl  <- paste0(what, ": ", test_lab, " vs ", ref_lab)
    sub0 <- paste0("pseudobulk DESeq2 | ", sum(is_t), " ", test_tag, " vs ", sum(!is_t), " ", ref_tag, " patients | ",
                   fmt(length(c_t)), " vs ", fmt(length(c_r)), " cells | ", nrow(tab), " genes tested")
    volcano(tab, ttl, sub0, test_lab, ref_lab, file.path(odir, "volcano.tiff"))
    dot_plot_de(sel, tab, st, test_lab, ref_lab, paste0(ttl, " - one row per patient"), file.path(odir, "dotplot.tiff"))
    vsd <- tryCatch(vst(dds, blind = TRUE), error = function(e) varianceStabilizingTransformation(dds, blind = TRUE))
    pc  <- plotPCA(vsd, intgroup = "condition", ntop = min(500, nrow(dds)), returnData = TRUE); pv <- round(100 * attr(pc, "percentVar"), 1)
    pc$condition <- factor(ifelse(pc$condition == "test", test_lab, ref_lab), levels = c(test_lab, ref_lab))
    p <- ggplot(pc, aes(PC1, PC2, colour = condition)) + geom_point(size = 3.5) +
      geom_text(aes(label = name), vjust = -1, size = 3.2, fontface = "bold", show.legend = FALSE) +
      scale_colour_manual(values = setNames(c("firebrick", "navy"), c(test_lab, ref_lab)), name = NULL) +
      labs(title = paste0(what, ": pseudobulk PCA of the patients"), x = paste0("PC1 (", pv[1], "%)"), y = paste0("PC2 (", pv[2], "%)")) +
      theme_classic(base_size = 12) + theme(plot.title = element_text(face = "bold"), legend.text = element_text(face = "bold"))
    ggsave(file.path(odir, "PCA.tiff"), p, width = 7.5, height = 6, dpi = dpi, device = "tiff", compression = "lzw", bg = "white")
  }
  out[, `:=`(n_genes_tested = nrow(tab), n_significant = nrow(sig), n_up = sum(tab$direction == up_nm), n_down = sum(tab$direction == dn_nm),
             lnc_tested = paste(intersect(lnc_on, tab$gene), collapse = ", "),
             lnc_significant = if (any(lnc_res$significant)) paste(lnc_res[significant == TRUE, paste0(gene, " (", direction, ")")], collapse = "; ") else "",
             status = "done")]
  message("  ", nrow(sig), " genes padj < ", padj_cut, " (", out$n_up, " higher, ", out$n_down, " lower in ", test_tag, ") of ", nrow(tab), " tested")
  attr(out, "sig") <- sig
  out
}


## =============================================================================
## STEP 4: PART 1 (same cell type) AND PART 2 (same matched cell state) BETWEEN CONDITIONS
## =============================================================================
## ---- de-part12
idx <- list(); sig_tabs <- list()
add <- function(r) { k <- paste(r$part, r$cohort, r$combination, r$comparison, r$group, sep = " | ")
                     idx[[k]] <<- r; s <- attr(r, "sig"); if (!is.null(s) && nrow(s)) sig_tabs[[k]] <<- s }
## a comparison that is not run: one row in the index with the reason (no folder)
no_run <- function(info, tst, rf, why) cbind(info, data.table(test = tst, ref = rf, test_tag = tst, ref_tag = rf, status = why, dir = NA_character_))
members_of <- function(sel_dt) paste(sel_dt[, .N, by = .(cohort, code, cell_state)][order(match(cohort, cohorts), code),
                                       sprintf("%s %s (%s, n=%s)", cohort, code, cell_state, fmt(N))], collapse = " + ")
for (cmp in names(comparisons)) {
  tst <- comparisons[[cmp]][["test"]]; rf <- comparisons[[cmp]][["ref"]]
  message("\n########## ", cmp_label(cmp), " ##########")
  pats <- list(test = patients[[tst]], ref = patients[[rf]])
  for (g in lineages) {                                                             # PART 1: all clusters of one cell type
    dt <- cells[excluded == FALSE & lineage == g & cohort %in% c(tst, rf)]
    info <- data.table(part = "1_Same_celltype", cohort = paste(tst, "vs", rf), combination = NA_integer_, comparison = cmp,
                       group = g, members = members_of(dt))
    miss <- setdiff(c(tst, rf), unique(dt$cohort))
    if (length(miss)) { add(no_run(info, tst, rf, paste0("not compared: no ", g, " in the ", paste(miss, collapse = " and "), " cell typing"))); next }
    message("PART 1 | ", g)
    add(run_de(dt$cell_id, cell_cohort, tst, rf, tst, rf, pats, file.path(out_dir, "1_Same_celltype", cmp, safe_name(g)), g,
               gene_filter(g, c(tst, rf)), min_samples_per_condition, info))
  }
  for (g in state_groups) {                                                         # PART 2: one matched cell state
    dt <- cells[excluded == FALSE & state_group == g & cohort %in% c(tst, rf)]
    lin <- unique(dt$lineage)
    info <- data.table(part = "2_Same_cell_state", cohort = paste(tst, "vs", rf), combination = NA_integer_, comparison = cmp,
                       group = g, members = members_of(dt))
    miss <- setdiff(c(tst, rf), unique(dt$cohort))
    if (length(miss)) { add(no_run(info, tst, rf, paste0("not compared: no ", g, " in the ", paste(miss, collapse = " and "), " cell typing"))); next }
    info[, same_cells_as_part1 := same_as_p1(g, c(tst, rf))]                    # tested anyway, so every same-name pair has its own result
    message("PART 2 | ", g)
    add(run_de(dt$cell_id, cell_cohort, tst, rf, tst, rf, pats, file.path(out_dir, "2_Same_cell_state", cmp, safe_name(g)), g,
               gene_filter(lin, c(tst, rf)), min_samples_per_condition, info))
  }
}


## =============================================================================
## STEP 5: PART 3, WITHIN-CONDITION RANDOMISATION, on each slide's own cell types and cell states
## =============================================================================
## ---- de-randomisation
make_combos <- function(ids, k, n, fixed = list(), apart = NULL, seed = rand_seed) {
  split_key <- function(g) paste(sort(c(paste(sort(g), collapse = ","), paste(sort(setdiff(ids, g)), collapse = ","))), collapse = " | ")
  all_g <- combn(sort(ids), k, simplify = FALSE)
  if (length(apart)) all_g <- Filter(function(g) sum(apart %in% g) == 1, all_g)           # the 'apart' patients on different sides
  keys  <- vapply(all_g, split_key, ""); all_g <- all_g[!duplicated(keys)]; keys <- keys[!duplicated(keys)]
  out <- lapply(fixed, function(g) sort(g)); fk <- vapply(out, split_key, "")
  if (length(apart) && any(vapply(out, function(g) sum(apart %in% g) != 1, TRUE))) stop("a fixed combination puts ", paste(apart, collapse = " and "), " together")
  pool <- which(!keys %in% fk)
  if (length(pool) < n - length(out)) stop("only ", length(pool) + length(out), " different combinations exist")
  set.seed(seed); pick <- pool[sample.int(length(pool), n - length(out))]
  c(out, all_g[pick])
}
combos <- rbindlist(lapply(cohorts, function(k) {
  ids <- intersect(patients[[k]], pt_tab$patient)
  g1s <- make_combos(ids, rand_size[[k]], n_random, rand_fixed[[k]] %||% list(), rand_apart[[k]])
  rbindlist(lapply(seq_along(g1s), function(j) data.table(condition = k, combination = j,
                   group_1 = paste(g1s[[j]], collapse = ", "), group_2 = paste(setdiff(ids, g1s[[j]]), collapse = ", "))))
}))
print(combos)
fwrite(combos, file.path(ovw_dir, "randomisation_combinations.csv"))

for (i in seq_len(nrow(combos))) {
  cb <- combos[i]; k <- cb$condition
  g1 <- strsplit(cb$group_1, ", ")[[1]]; g2 <- strsplit(cb$group_2, ", ")[[1]]
  message("\n########## PART 3 | ", k, " combination ", cb$combination, ": ", cb$group_1, "  vs  ", cb$group_2, " ##########")
  cond_g <- setNames(ifelse(cell_patient %in% g1, "Group 1", "Group 2"), names(cell_patient))
  root <- file.path(out_dir, "3_Within_condition_randomisation", k, paste0("combination_", cb$combination))
  ck <- cells[cohort == k & excluded == FALSE]
  own_lin <- intersect(lineages, unique(ck$lineage))
  jobs <- lapply(own_lin, function(g) list(branch = "1_Same_celltype", group = g, sel = ck[lineage == g, cell_id], lab = g))
  multi <- ck[, .(n_cl = uniqueN(cluster)), by = lineage][n_cl > 1, lineage]                  # this slide's own cell states,
  st_k <- unique(ck[lineage %in% multi, .(lineage, cluster, state)])[order(match(lineage, lineages), state)]   # where a type has several
  jobs <- c(jobs, lapply(seq_len(nrow(st_k)), function(j) list(branch = "2_Same_cell_state", group = st_k$state[j],
                                                               sel = ck[cluster == st_k$cluster[j], cell_id], lab = st_k$lineage[j])))
  for (j in jobs) {
    message("PART 3 | ", k, " ", cb$combination, " | ", j$group)
    info <- data.table(part = "3_Within_condition", cohort = k, combination = cb$combination, comparison = paste0(k, "_group1_vs_group2"),
                       group = j$group, members = j$branch, group_1 = cb$group_1, group_2 = cb$group_2)
    add(run_de(j$sel, cond_g, "Group 1", "Group 2", "group_1", "group_2", list(test = g1, ref = g2),
               file.path(root, j$branch, safe_name(j$group)), paste(k, j$group), gene_filter(j$lab, k), min_samples_per_group_rnd, info, plots = FALSE))
  }
}


## =============================================================================
## STEP 6: THE INDEX OF ALL COMPARISONS, THE WORKBOOK AND THE OVERVIEW PLOT
## =============================================================================
## ---- de-index
index <- rbindlist(lapply(idx, function(r) { a <- copy(r); attr(a, "sig") <- NULL; a }), fill = TRUE)
index[startsWith(dir, out_dir), dir := substring(dir, nchar(out_dir) + 2L)]                          # folders relative to out_dir
fwrite(index, file.path(out_dir, "de_index.csv"))
print(index[, .(part, cohort, combination, group, n_genes_tested, n_significant, status)], nrows = 500)

hs  <- openxlsx::createStyle(textDecoration = "bold", fgFill = "#DDEBF7")
lst <- openxlsx::createStyle(textDecoration = "bold", fgFill = "#C6EFCE", fontColour = "#006100")
wb  <- openxlsx::createWorkbook()
openxlsx::addWorksheet(wb, "Summary"); openxlsx::writeData(wb, "Summary", index, headerStyle = hs); openxlsx::freezePane(wb, "Summary", firstRow = TRUE)
openxlsx::addWorksheet(wb, "Randomisation"); openxlsx::writeData(wb, "Randomisation", combos, headerStyle = hs)
used <- c("Summary", "Randomisation")
for (k in names(sig_tabs)) {
  r <- idx[[k]]; sg <- sig_tabs[[k]]
  nm <- substr(safe_name(paste0(sub("_.*", "", r$part), "_", if (is.na(r$combination)) sub("_vs_", "v", r$comparison) else paste0(r$cohort, r$combination), "_", r$group)), 1, 31)
  nm <- make.unique(c(used, nm), sep = "_")[length(used) + 1]; used <- c(used, nm)
  openxlsx::addWorksheet(wb, nm); openxlsx::writeData(wb, nm, sg, headerStyle = hs); openxlsx::freezePane(wb, nm, firstRow = TRUE)
  if (any(sg$lncRNA_of_interest)) openxlsx::addStyle(wb, nm, lst, rows = which(sg$lncRNA_of_interest) + 1, cols = seq_len(ncol(sg)), gridExpand = TRUE)
}
openxlsx::saveWorkbook(wb, file.path(out_dir, "DE_results_smiDE_filtered.xlsx"), overwrite = TRUE)

pd <- index[part %in% c("1_Same_celltype", "2_Same_cell_state") & status == "done", .(part, comparison, group, Higher = n_up, Lower = -n_down)]
if (nrow(pd)) {
  pd <- melt(pd, id.vars = c("part", "comparison", "group"), variable.name = "direction", value.name = "n")
  pd[, comparison := factor(cmp_label(comparison), levels = cmp_label(names(comparisons)))]
  pd[, part := factor(part, levels = c("1_Same_celltype", "2_Same_cell_state"), labels = c("Same cell type", "Same cell state"))]
  p <- ggplot(pd, aes(n, group, fill = direction)) + geom_col(width = 0.75) + geom_vline(xintercept = 0) +
    facet_grid(part ~ comparison, scales = "free_y", space = "free_y") +
    scale_fill_manual(values = c(Higher = "firebrick", Lower = "navy"),
                      labels = c(Higher = "higher in the first condition", Lower = "lower in the first condition"), name = NULL) +
    scale_x_continuous(labels = abs) +
    labs(title = paste0(study, ": significant genes (padj < ", padj_cut, "), pseudobulk DESeq2, smiDE-filtered"),
         x = "number of genes (left = lower, right = higher in the first condition)", y = NULL) +
    theme_bw(base_size = 11) + theme(plot.title = element_text(face = "bold"), strip.text = element_text(face = "bold"),
                                     axis.text.y = element_text(face = "bold"), legend.position = "bottom")
  ggsave(file.path(out_dir, "DE_overview_n_significant.tiff"), p, width = 14, height = 3 + 0.3 * uniqueN(pd[, .(part, group)]),
         dpi = dpi, device = "tiff", compression = "lzw", bg = "white", limitsize = FALSE)
}

fwrite(data.table(parameter = c("separate runs", "QC objects", "label map", "patients", "comparisons", "min_cells_per_sample",
                                "min_samples_per_condition (PART 1, 2)", "min_samples_per_group (PART 3)", "filterByExpr min.count",
                                "filterByExpr min.total.count", "smiDE overlap radius (mm)", "smiDE overlap ratio cut",
                                "smiDE neighbours", "smiDE rule", "test", "padj", "lncRNA probes", "randomisation seed", "names of the clusters"),
                  value = c(paste(runs$cohort, runs$n_dir, sep = ": ", collapse = " | "), paste(runs$cohort, runs$input_rds, sep = ": ", collapse = " | "),
                            map_f, paste(vapply(cohorts, function(k) paste0(k, ": ", paste(patients[[k]], collapse = ", ")), ""), collapse = " | "),
                            paste(cmp_label(names(comparisons)), collapse = ", "), min_cells_per_sample, min_samples_per_condition,
                            min_samples_per_group_rnd, min_count, min_total_count, overlap_radius_mm, overlap_ratio_cut,
                            "other cell types (aligned cell type of Table 2; each low-quality cluster its own label)", "removed if at risk in either condition",
                            "DESeq2 Wald test, design ~ condition, one sample = one patient",
                            paste0("Benjamini-Hochberg < ", padj_cut),
                            paste(lnc_genes, collapse = ", "), rand_seed,
                            if (names_from == "script") "aligned_names of this script, checked by cluster letter and number of cells (00_overview/names_check.csv)" else "each run's Table2_cell_types.csv")),
       file.path(out_dir, "parameters.csv"))
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
message("Done: ", nrow(index), " comparisons; results in ", out_dir)
