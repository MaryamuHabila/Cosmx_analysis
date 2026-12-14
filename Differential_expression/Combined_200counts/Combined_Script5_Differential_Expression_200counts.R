## =============================================================================
## Combined_Script5_Differential_Expression_200counts.R - differential expression between Control, TAA and AAA
## Lives in: /Users/maryamuhabilausman/Desktop/Cosmx_analysis/Unsupervised_clustering_latest/Combined/Combined_Script5_Differential_Expression_200counts.R
## =============================================================================
## All R code of the workbook page "Combined_Control_TAA_and_AAA_200counts_Differential_Expression"
## (Combined_Control_TAA_and_AAA_200counts_Differential_Expression.qmd). Run this script first, then render the page.
##
## It uses the ONE combined clustering and its cell typing (Combined_Script4_Unsupervised_InSituType_200counts.R):
##   - raw counts:  <res_dir>/00_combined_object/Combined_Control_TAA_and_AAA_200counts.RDS
##   - clusters:    <res_dir>/N<n>/cells_cluster.csv                      (cluster, slide, section of every cell)
##   - names:       <res_dir>/N<n>/Celltyping_results/Table2_cell_types.csv (cell type, code and cell state of every cluster)
##
## Every result is smiDE-filtered: genes at risk of segmentation error (smiDE::overlap_ratio_metric, ratio >= 1) are
## removed before testing. One sample = one patient (tissue section): the raw counts of a patient's cells of one group
## are summed (pseudobulk) and DESeq2 compares the patients, design ~ condition.
##
## PART 1  same cell type between conditions   (cell states of one cell type pooled: SMC1 + SMC2, Mac1 + Mac2, T + B, PlasmaL + PlasmaK)
## PART 2  same cell state between conditions  (one cluster against itself), for every cell type of more than one cluster
##           comparisons, log2FC = first / second:  TAA vs Control, AAA vs Control, TAA vs AAA
##           low-quality clusters are never compared (they are still neighbours in the smiDE filter)
##           the KRT18+ cluster (VSMC-derived KRT18+ stressed cells / KRT18+ dedifferentiated VSMCs) is a cell type of its
##           own: it is NEVER pooled with the smooth muscle cells and is compared only with KRT18+ cells (the script checks this)
## PART 3  within-condition randomisation (a null check): the patients of ONE condition split at random into two groups,
##           3 combinations per condition (Control 4 vs 3, TAA 3 vs 3, AAA 3 vs 3, AAA45 and AAA38 never together),
##           every cell type and cell state of PART 1 and PART 2 tested, tables only.
##
## OUTPUT  <res_dir>/Differential_Expression/smiDE_filtered/
##   00_overview/   patients.csv, cells_per_celltype_per_condition.csv, cells_per_group_per_patient.csv,
##                  patients_with_enough_cells.csv, randomisation_combinations.csv, lncRNAs_of_interest_on_panel.csv
##   Overlap_ratio/ smiDE overlap ratios per condition (cached)
##   1_Same_celltype/<comparison>/<cell type>/      2_Same_cell_state/<comparison>/<cell state>/
##   3_Within_condition_randomisation/<condition>/combination_<k>/<1_Same_celltype|2_Same_cell_state>/<group>/
##     each folder: all_genes.csv  significant.csv  table_shown.csv  lncRNAs_of_interest.csv  samples.csv
##                  gene_filters.csv  pseudobulk_raw_counts.csv  normalised_counts.csv  dds.RDS
##                  volcano.tiff  dotplot.tiff  dotplot_values.csv  PCA.tiff        (plots: PART 1 and 2 only)
##                  or SKIPPED_why.txt + samples.csv
##   de_index.csv   one row per comparison: what was compared, cells, patients, genes tested, significant genes, status
##   DE_results_smiDE_filtered.xlsx   summary + every significant table (lncRNA rows in green)
##   DE_overview_n_significant.tiff, parameters.csv, sessionInfo.txt
##
## RUN: step by step (Cmd+Enter), or  source("Combined_Script5_Differential_Expression_200counts.R", echo = TRUE)
## Install once (if missing):
##   BiocManager::install(c("DESeq2", "edgeR", "apeglm"))
##   remotes::install_github("Nanostring-Biostats/CosMx-Analysis-Scratch-Space", subdir = "_code/smiDE", ref = "Main")
## =============================================================================

## ---- de-setup
suppressPackageStartupMessages({
  library(data.table); library(Matrix); library(ggplot2); library(DESeq2)
})

## the run: the combined object, its clustering and its cell typing
run_name   <- "Combined_Control_TAA_and_AAA_200counts"
study      <- run_name
res_dir    <- Sys.getenv("DE_RES_DIR", "/Volumes/Untitled 2/Celltyping_Dec/Combined_Control_200counts_minus08_set2_TAA_and_AAA_200counts")   # <- change here
comb_file  <- file.path(res_dir, "00_combined_object", paste0(run_name, ".RDS"))
de_dir     <- file.path(res_dir, "Differential_Expression")
out_dir    <- file.path(de_dir, "smiDE_filtered")                       # every result of this script is smiDE-filtered

## the conditions, their patients (one tissue section = one patient) and the three comparisons (log2FC = test / ref)
cohorts  <- c("Control", "TAA", "AAA")
patients <- list(Control = paste0("C", 1:7),
                 TAA     = paste0("TAA", 1:6),
                 AAA     = c("AAA2", "AAA38", "AAA40", "AAA45", "AAA46", "AAA48"))
comparisons <- list(TAA_vs_Control = c(test = "TAA", ref = "Control"),
                    AAA_vs_Control = c(test = "AAA", ref = "Control"),
                    TAA_vs_AAA     = c(test = "TAA", ref = "AAA"))
sample_sheet <- file.path(de_dir, "sample_sheet.csv")    # optional: cohort, section, patient (if section names do not name the patient)
max_missing_frac <- 0.01   # clustered cells absent from the combined object: left out (with a warning) up to 1%, else the script stops

## what is compared
exclude_regex  <- "^Low-quality"                          # cell types never compared (still neighbours in the smiDE filter)
apart_regex    <- "KRT18"                                 # clusters whose code matches: their cell type must hold them alone (never pooled with SMCs)
celltype_order <- c("Smooth muscle cells", "Endothelial cells", "Fibroblasts", "Macrophages", "Lymphocytes",
                    "Plasma cells", "VSMC-derived KRT18+ stressed cells")   # order of the page; cell types not listed follow
repeat_single_state <- FALSE   # FALSE: a cell state is compared on its own (PART 2) only if its cell type has more than one;
                               #        a cell type of ONE cluster is the same cells in PART 1 and PART 2

## DE settings
min_cells_per_sample      <- 20      # a patient enters a comparison with >= 20 cells of the group
min_samples_per_condition <- 3       # PART 1 and 2: >= 3 such patients in EACH condition
min_samples_per_group_rnd <- 2       # PART 3: >= 2 such patients in EACH random group (groups have 3 or 4 patients)
min_count       <- 10                # edgeR::filterByExpr
min_total_count <- 15
padj_cut        <- 0.05
n_top_table     <- 20                # no significant gene: top 20 higher and top 20 lower (by p-value) are shown
n_dot_sig       <- 15                # dot plot: up to 15 significant genes per direction ...
n_dot_ns        <- 10                # ... or the 10 smallest p-values per direction when none is significant
dot_cap         <- 15                # dot size reaches its maximum at 15% of cells
n_label         <- 15                # genes named on the volcano
dpi             <- 300

## lncRNAs of interest: own block in every dot plot, circled and named in green on every volcano, flagged in every table
lnc_genes  <- c("LINC02398", "AC005332.9", "AC024901.1-1", "AC024901.1-2", "AC024901.1-3")   # as in Combined_Script4 (200 counts)
lnc_colour <- "darkgreen"

## smiDE segmentation-error filter
overlap_radius_mm <- 0.05            # neighbours within 50 um
overlap_ratio_cut <- 1               # ratio >= 1 -> at risk -> removed (in EITHER condition of a comparison)
recompute_overlap <- FALSE           # FALSE = reuse Overlap_ratio/*.RDS when made with the same labels
px_size_um        <- 0.12028

## PART 3: within-condition randomisation
rand_seed   <- 2026
n_random    <- 3                                         # combinations per condition
rand_size   <- c(Control = 4, TAA = 3, AAA = 3)          # patients in group 1 (group 2 = the others)
rand_fixed  <- list(Control = list(c("C3", "C4", "C5", "C6")))   # combinations given by hand (used first)
rand_apart  <- list(AAA = c("AAA45", "AAA38"))           # never in the same group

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
stopifnot("the combined object is missing - run Combined_Script4_Unsupervised_InSituType_200counts.R first" = file.exists(comb_file))
chosen_f <- file.path(res_dir, "00_choose_n_evidence", "chosen_n_report.txt")
n_used <- if (file.exists(chosen_f)) as.integer(sub("^chosen n = ", "", readLines(chosen_f)[1])) else {
  nd <- grep("^N[0-9]+$", basename(list.dirs(res_dir, recursive = FALSE)), value = TRUE)
  if (length(nd) != 1) stop("no chosen_n_report.txt and not exactly one N<n> folder in ", res_dir)
  as.integer(sub("^N", "", nd))
}
n_dir  <- file.path(res_dir, paste0("N", n_used))
## the cell typing of Combined_Script4 (200 counts: N<n>/Celltyping_results; older runs: <res_dir>/Celltyping_Results)
ct_dir <- c(file.path(n_dir, "Celltyping_results"), file.path(res_dir, c("Celltyping_results", "Celltyping_Results", "CellTyping_Results")))
ct_dir <- c(ct_dir[file.exists(file.path(ct_dir, "Table2_cell_types.csv"))], ct_dir)[1]
stopifnot("Table2_cell_types.csv is missing - run STEP 4 of Combined_Script4_Unsupervised_InSituType_200counts.R first" =
            file.exists(file.path(ct_dir, "Table2_cell_types.csv")))
ov_dir <- file.path(out_dir, "Overlap_ratio"); ovw_dir <- file.path(out_dir, "00_overview")
for (d in c(out_dir, ov_dir, ovw_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
message("clustering:  ", n_dir, "\ncell typing: ", ct_dir, "\nresults:     ", out_dir)


## =============================================================================
## STEP 1: THE CELLS, THEIR CELL TYPE AND CELL STATE, THEIR CONDITION AND PATIENT
## =============================================================================
## ---- de-labels
cc  <- fread(file.path(n_dir, "cells_cluster.csv"))
idc <- pick_col(names(cc), c("cell_id", "cell", "cellID", "cell_ID"))
cdc <- pick_col(names(cc), c("condition", "study", "dataset", "label"))
scc <- pick_col(names(cc), c("section", "section_id"))
cells <- data.table(cell_id = as.character(cc[[idc]]), cluster = as.character(cc$cluster),
                    cohort  = if (!is.na(cdc)) as.character(cc[[cdc]]) else NA_character_,
                    section = if (!is.na(scc)) as.character(cc[[scc]]) else NA_character_,
                    x_plot  = if ("x_plot" %in% names(cc)) as.numeric(cc$x_plot) else NA_real_,
                    y_plot  = if ("y_plot" %in% names(cc)) as.numeric(cc$y_plot) else NA_real_)
rm(cc)
for (k in cohorts) cells[(is.na(cohort) | !cohort %in% cohorts) & startsWith(tolower(cell_id), tolower(paste0(k, "_"))), cohort := k]
if (any(!cells$cohort %in% cohorts)) stop(sum(!cells$cohort %in% cohorts), " cells without a condition (Control, TAA or AAA)")

t2 <- fread(file.path(ct_dir, "Table2_cell_types.csv"))
setnames(t2, c("Cluster", "Cell type (full)", "Cell type (code)", "Cell State"), c("cluster", "cell_type", "code", "cell_state"))
t2[, cluster := as.character(cluster)]
if (!setequal(t2$cluster, unique(cells$cluster)))
  stop("clusters of cells_cluster.csv (", paste(sort(unique(cells$cluster)), collapse = " "), ") differ from Table2_cell_types.csv (",
       paste(sort(t2$cluster), collapse = " "), ")")
cells <- merge(cells, t2[, .(cluster, cell_type, code, cell_state)], by = "cluster")
cells[, excluded := grepl(exclude_regex, cell_type, ignore.case = TRUE)]
cells[, ov_label := fifelse(excluded, code, cell_type)]                 # smiDE neighbours: other cell types; each low-quality cluster its own
cells[, state := fifelse(code == cell_state, cell_state, paste0(code, " - ", cell_state))]

## the KRT18+ cells form a cell type of their own: never pooled with the smooth muscle cells (SMC1, SMC2)
apart_ct <- cells[grepl(apart_regex, code), unique(cell_type)]
if (length(apart_ct)) {
  mixed <- cells[cell_type %in% apart_ct & !grepl(apart_regex, code), unique(code)]
  if (length(mixed)) stop("the cell type '", paste(apart_ct, collapse = ", "), "' of the KRT18+ cluster also holds ", paste(mixed, collapse = ", "),
                          ". The KRT18+ cells must be a cell type of their own (Table2_cell_types.csv, Combined_Script4 ct_spec).")
  message("kept apart (a cell type of its own, compared only with itself): ", paste(apart_ct, collapse = ", "))
}

## the cell types and cell states compared, in the order of the page
ct_all    <- unique(cells[excluded == FALSE, cell_type])
celltypes <- c(intersect(celltype_order, ct_all), sort(setdiff(ct_all, celltype_order)))
states    <- unique(cells[excluded == FALSE, .(cell_type, code, cell_state, state, cluster)])
states    <- states[order(match(cell_type, celltypes), code)]
states_all <- copy(states)                                             # every cell state (shown in the overview tables)
if (!repeat_single_state) states <- states[cell_type %in% states[, .N, by = cell_type][N > 1, cell_type]]
message(if (nrow(states)) paste0("PART 2 compares the cell states of: ", paste(unique(states$cell_type), collapse = ", "))
        else "PART 2 is not run: every cell type is a single cell state, so PART 1 already compares every cell state")
message(length(celltypes), " cell types (", nrow(states_all), " cell states) are compared (low-quality clusters excluded: ",
        paste(unique(cells[excluded == TRUE, code]), collapse = ", "), ")")

## ---- de-counts
suppressPackageStartupMessages(library(SeuratObject))
message("reading the combined object: ", comb_file)
obj <- readRDS(comb_file)
nl  <- tryCatch(length(SeuratObject::Layers(obj[[rna]], search = "counts")), error = function(e) 1L)
if (nl > 1) obj <- SeuratObject::JoinLayers(obj, assay = rna)
m   <- SeuratObject::LayerData(obj, assay = rna, layer = "counts")
md  <- obj[[]]
rm(obj); invisible(gc())
## cell names: the combined object names cells <slide>_<cell>; the clustering may write them in another form, and
## not necessarily the same form on every slide -> each slide is matched on its own, with its own best form
id_forms <- function(old, slide) {
  base <- sub(paste0("^", slide, "_"), "", old)
  unique(list(old, base, paste0(slide, "_", base), paste0(slide, ":", base), paste0(base, "_", slide),
              paste0(tolower(slide), "_", base), paste0(slide, "_", old)))
}
obj_slide <- if ("study" %in% names(md)) as.character(md$study) else sub("^(Control|TAA|AAA)_.*$", "\\1", colnames(m))
keep <- rep(NA_integer_, nrow(cells)); match_log <- list()
for (k in cohorts) {
  ik <- which(cells$cohort == k); jo <- which(obj_slide == k)
  if (!length(jo)) { jo <- seq_len(ncol(m)) }                              # no slide column: search all cells
  forms <- id_forms(colnames(m)[jo], k)
  hits  <- vapply(forms, function(v) sum(cells$cell_id[ik] %in% v), 0)
  v     <- forms[[which.max(hits)]]
  keep[ik] <- jo[match(cells$cell_id[ik], v)]
  match_log[[k]] <- data.table(condition = k, clustered = length(ik), in_object = length(jo), matched = max(hits))
}
match_log <- rbindlist(match_log)[, not_found := clustered - matched]
print(match_log)
fwrite(match_log, file.path(ovw_dir, "cells_matched_to_combined_object.csv"))
miss_cells <- cells[is.na(keep)]
if (nrow(miss_cells)) {
  fwrite(miss_cells[, .(cell_id, cohort, section, cluster, code)], file.path(ovw_dir, "clustered_cells_not_in_combined_object.csv"))
  message("clustered cells not found in the combined object, per condition and cluster:")
  print(dcast(miss_cells[, .N, by = .(cohort, code)], code ~ cohort, value.var = "N", fill = 0))
  if (nrow(miss_cells) / nrow(cells) > max_missing_frac)
    stop(fmt(nrow(miss_cells)), " clustered cells (", round(100 * nrow(miss_cells) / nrow(cells), 2), "%) are not in the combined object - ",
         "wrong object? See 00_overview/clustered_cells_not_in_combined_object.csv")
  warning(fmt(nrow(miss_cells)), " clustered cells (", round(100 * nrow(miss_cells) / nrow(cells), 2), "%) are not in the combined object ",
          "and are left out (listed in 00_overview/clustered_cells_not_in_combined_object.csv)")
  cells <- cells[!is.na(keep)]; keep <- keep[!is.na(keep)]
}
message(fmt(length(keep)), " clustered cells matched to the combined object")
counts <- m[grep(ctrl_regex, rownames(m), invert = TRUE), keep, drop = FALSE]; colnames(counts) <- cells$cell_id
md     <- md[keep, , drop = FALSE]; rownames(md) <- cells$cell_id
rm(m); invisible(gc())
if (!inherits(counts, "dgCMatrix")) counts <- as(as(counts, "CsparseMatrix"), "dgCMatrix")
stopifnot("counts are not integers - RAW counts needed" = all(counts@x == round(counts@x)))
## coordinates for the smiDE neighbours (slide coordinates if the object has them, else those of the clustering)
xc <- pick_col(names(md), c("x_slide_mm", "CenterX_global_px", "x_global_px", "sdimx")); yc <- pick_col(names(md), c("y_slide_mm", "CenterY_global_px", "y_global_px", "sdimy"))
if (!is.na(xc) && !is.na(yc)) cells[, `:=`(x = as.numeric(md[[xc]]), y = as.numeric(md[[yc]]))] else cells[, `:=`(x = x_plot, y = y_plot)]
if (anyNA(cells$section)) { sc <- pick_col(names(md), c("section_id", "section", "sample_id")); cells[, section := as.character(md[[sc]])] }
rm(md); invisible(gc())
message(fmt(nrow(counts)), " genes (control probes removed) x ", fmt(ncol(counts)), " cells")

lnc_tab <- data.table(lncRNA = lnc_genes, on_panel = lnc_genes %in% rownames(counts))
lnc_on  <- lnc_tab[on_panel == TRUE, lncRNA]
fwrite(lnc_tab, file.path(ovw_dir, "lncRNAs_of_interest_on_panel.csv"))
if (!all(lnc_tab$on_panel)) warning("lncRNAs not on the panel: ", paste(lnc_tab[on_panel == FALSE, lncRNA], collapse = ", "))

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
cell_patient <- setNames(cells$patient, cells$cell_id)
cell_cohort  <- setNames(cells$cohort, cells$cell_id)

## ---- de-celltypes-found
## how many cells of every cell type and cell state in each condition, and in how many patients there are enough of them
ct_found <- dcast(cells[, .N, by = .(cell_type, code, cell_state, cluster, excluded, cohort)],
                  cell_type + code + cell_state + cluster + excluded ~ cohort, value.var = "N", fill = 0)
for (k in cohorts) if (!k %in% names(ct_found)) ct_found[, (k) := 0L]
setcolorder(ct_found, c("cell_type", "code", "cell_state", "cluster", "excluded", cohorts))
ct_found <- ct_found[order(excluded, match(cell_type, celltypes), code)]
fwrite(ct_found, file.path(ovw_dir, "cells_per_celltype_per_condition.csv"))
per_pat <- rbind(cells[excluded == FALSE, .(level = "cell type", group = cell_type, cohort, patient)],
                 cells[excluded == FALSE, .(level = "cell state", group = state, cohort, patient)])
per_pat <- per_pat[, .N, by = .(level, group, cohort, patient)]
fwrite(dcast(per_pat, level + group ~ patient, value.var = "N", fill = 0), file.path(ovw_dir, "cells_per_group_per_patient.csv"))
enough <- per_pat[N >= min_cells_per_sample, .(n = .N), by = .(level, group, cohort)]
enough <- dcast(enough, level + group ~ cohort, value.var = "n", fill = 0)
grid_ <- rbind(data.table(level = "cell type", group = celltypes), data.table(level = "cell state", group = states_all$state))
enough <- merge(grid_, enough, by = c("level", "group"), all.x = TRUE, sort = FALSE)
for (k in cohorts) { if (!k %in% names(enough)) enough[, (k) := 0L]; enough[is.na(get(k)), (k) := 0L] }
for (cmp in names(comparisons)) { t_ <- comparisons[[cmp]][["test"]]; r_ <- comparisons[[cmp]][["ref"]]
  enough[, (cmp) := fifelse(get(t_) >= min_samples_per_condition & get(r_) >= min_samples_per_condition, "tested", "too few patients")] }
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
    if (identical(z$labels, lab_now)) { message("  reading ", basename(f)); return(z$res) }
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
  mm <- counts[, x$cell_id, drop = FALSE]
  nf <- mean(Matrix::colSums(mm)) / pmax(Matrix::colSums(mm), 1); mm@x <- mm@x * rep(nf, diff(mm@p))
  mdd <- data.frame(cell_id = x$cell_id, ov_celltype = x$lab, sdimx = x$sdimx, sdimy = x$sdimy, stringsAsFactors = FALSE)
  message("  smiDE::overlap_ratio_metric ", tag, " (", fmt(nrow(mdd)), " cells) ... can take a while")
  res <- as.data.table(smiDE::overlap_ratio_metric(assay_matrix = mm, metadata = mdd, cellid_col = "cell_id",
                                                   cluster_col = "ov_celltype", sdimx_col = "sdimx", sdimy_col = "sdimy",
                                                   radius = overlap_radius_mm))
  setnames(res, "ov_celltype", "label")
  saveRDS(list(res = res, labels = lab_now), f); fwrite(res, sub("\\.RDS$", ".csv", f))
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
  lnc_txt <- if (nrow(lnc_d)) paste0("\nlncRNAs of interest (green circles): ",
                                     paste0(lnc_d$gene, " (padj ", signif(lnc_d$padj, 2), ")", collapse = ", ")) else "\nlncRNAs of interest: none tested here"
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
             if (length(lnc_on)) data.table(gene = lnc_on, block = "lncRNAs of interest"))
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
             colour = ifelse(r$values == "lncRNAs of interest", lnc_colour, "black")) +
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
## sel = cells of the group in both conditions; cond_of = condition label of every cell; pats = patients of each side
run_de <- function(sel, cond_of, test_lab, ref_lab, test_tag, ref_tag, pats, odir, what, gfilt, min_samples, info, plots = TRUE) {
  dir.create(odir, recursive = TRUE, showWarnings = FALSE)
  unlink(list.files(odir, full.names = TRUE))                                  # a folder holds one run only
  st <- rbind(data.table(condition = test_lab, patient = pats$test), data.table(condition = ref_lab, patient = pats$ref))
  st[, n_cells := as.integer(table(factor(cell_patient[sel], levels = patient))[patient])]
  st[is.na(n_cells), n_cells := 0L][, included := n_cells >= min_cells_per_sample]
  fwrite(st, file.path(odir, "samples.csv"))
  n_t <- st[included == TRUE & condition == test_lab, .N]; n_r <- st[included == TRUE & condition == ref_lab, .N]
  out <- cbind(info, data.table(test = test_lab, ref = ref_lab, test_tag = test_tag, ref_tag = ref_tag,
                                n_patients_test = n_t, n_patients_ref = n_r,
                                n_cells_test = sum(st[condition == test_lab]$n_cells), n_cells_ref = sum(st[condition == ref_lab]$n_cells),
                                n_genes_panel = nrow(counts), n_removed_smiDE = NA_integer_, n_removed_low_expr = NA_integer_,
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
  safe_g <- gfilt$overlap_safe[match(rownames(pb), gfilt$gene)]; safe_g[is.na(safe_g)] <- FALSE
  expr_g <- edgeR::filterByExpr(pb, group = coldata$condition, lib.size = colSums(pb), min.count = min_count, min.total.count = min_total_count)
  keep_g <- safe_g & expr_g
  gf <- copy(gfilt)[match(rownames(pb), gene)]
  gf[, `:=`(expressed = expr_g, tested = keep_g,
            reason = fifelse(keep_g, "tested", fifelse(!safe_g & !expr_g, "smiDE overlap ratio >= 1 and low expression",
                                                       fifelse(!safe_g, "smiDE overlap ratio >= 1 (segmentation risk)", "low expression"))))]
  fwrite(gf, file.path(odir, "gene_filters.csv"))
  out[, `:=`(n_removed_smiDE = sum(!safe_g), n_removed_low_expr = sum(safe_g & !expr_g))]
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
## STEP 4: PART 1 (same cell type) AND PART 2 (same cell state) BETWEEN CONDITIONS
## =============================================================================
## ---- de-part12
idx <- list(); sig_tabs <- list()
add <- function(r) { k <- paste(r$part, r$cohort, r$combination, r$comparison, r$group, sep = " | ")
                     idx[[k]] <<- r; s <- attr(r, "sig"); if (!is.null(s) && nrow(s)) sig_tabs[[k]] <<- s }
for (cmp in names(comparisons)) {
  tst <- comparisons[[cmp]][["test"]]; rf <- comparisons[[cmp]][["ref"]]
  message("\n########## ", cmp_label(cmp), " ##########")
  pats <- list(test = patients[[tst]], ref = patients[[rf]])
  for (ct in celltypes) {                                                          # PART 1: all clusters of one cell type
    message("PART 1 | ", ct)
    mem <- unique(cells[cell_type == ct, .(code, cell_state)])
    info <- data.table(part = "1_Same_celltype", cohort = paste(tst, "vs", rf), combination = NA_integer_, comparison = cmp,
                       group = ct, members = paste0(mem$code, " (", mem$cell_state, ")", collapse = " + "))
    add(run_de(cells[cell_type == ct & cohort %in% c(tst, rf), cell_id], cell_cohort, tst, rf, tst, rf, pats,
               file.path(out_dir, "1_Same_celltype", cmp, safe_name(ct)), ct, gene_filter(ct, c(tst, rf)), min_samples_per_condition, info))
  }
  for (i in seq_len(nrow(states))) {                                               # PART 2: one cluster against itself
    s <- states[i]; message("PART 2 | ", s$state)
    info <- data.table(part = "2_Same_cell_state", cohort = paste(tst, "vs", rf), combination = NA_integer_, comparison = cmp,
                       group = s$state, members = paste0(s$code, " (cluster ", s$cluster, ", ", s$cell_type, ")"))
    add(run_de(cells[cluster == s$cluster & cohort %in% c(tst, rf), cell_id], cell_cohort, tst, rf, tst, rf, pats,
               file.path(out_dir, "2_Same_cell_state", cmp, safe_name(s$state)), s$state, gene_filter(s$cell_type, c(tst, rf)),
               min_samples_per_condition, info))
  }
}


## =============================================================================
## STEP 5: PART 3, WITHIN-CONDITION RANDOMISATION (patients of one condition split at random into two groups)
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
  jobs <- c(lapply(celltypes, function(ct) list(branch = "1_Same_celltype", group = ct, sel = cells[cohort == k & cell_type == ct, cell_id], lab = ct)),
            lapply(seq_len(nrow(states)), function(j) { s <- states[j]
              list(branch = "2_Same_cell_state", group = s$state, sel = cells[cohort == k & cluster == s$cluster, cell_id], lab = s$cell_type) }))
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
print(index[, .(part, cohort, combination, group, n_patients_test, n_patients_ref, n_genes_tested, n_significant, status)], nrows = 500)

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

pd <- index[part != "3_Within_condition" & status == "done", .(part, comparison, group, Higher = n_up, Lower = -n_down)]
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

fwrite(data.table(parameter = c("combined object", "clustering", "cell typing", "patients", "comparisons", "min_cells_per_sample",
                                "min_samples_per_condition (PART 1, 2)", "min_samples_per_group (PART 3)", "filterByExpr min.count",
                                "filterByExpr min.total.count", "smiDE overlap radius (mm)", "smiDE overlap ratio cut",
                                "smiDE neighbours", "smiDE rule", "test", "padj", "lncRNAs of interest", "kept apart (own cell type)",
                                "randomisation seed"),
                  value = c(comb_file, n_dir, file.path(ct_dir, "Table2_cell_types.csv"),
                            paste(vapply(cohorts, function(k) paste0(k, ": ", paste(patients[[k]], collapse = ", ")), ""), collapse = " | "),
                            paste(cmp_label(names(comparisons)), collapse = ", "), min_cells_per_sample, min_samples_per_condition,
                            min_samples_per_group_rnd, min_count, min_total_count, overlap_radius_mm, overlap_ratio_cut,
                            "other cell types (each low-quality cluster its own label)", "removed if at risk in either condition",
                            "DESeq2 Wald test, design ~ condition, one sample = one patient", paste0("Benjamini-Hochberg < ", padj_cut),
                            paste(lnc_genes, collapse = ", "),
                            if (length(apart_ct)) paste0(paste(apart_ct, collapse = ", "), " (never pooled with the smooth muscle cells)") else "none",
                            rand_seed)),
       file.path(out_dir, "parameters.csv"))
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
message("Done: ", nrow(index), " comparisons; results in ", out_dir)
