## =============================================================================
## Combined_Control_TAA_and_AAA_Script6_DE_smiDE_applied_vs_without_smiDE_200counts.R
##   TAA vs Control, AAA vs Control and TAA vs AAA, each shown twice: smiDE applied | without smiDE
## Lives in, and saves its results to: /Users/maryamuhabilausman/Desktop/ST_Quato/DE/Combined_200/version2/
## =============================================================================
## All R code of the page Combined_Control_TAA_and_AAA_200counts_DE_smiDE_applied_vs_without_smiDE.qmd: run this first, then render.
## Script5 and its results are NOT changed: its folder (old_dir) is only read (smiDE overlap ratios, sample_sheet.csv).
##
## PSEUDOBULK: the raw counts of all cells of one patient in one group are summed; one sample = one patient (7 Control, 6 TAA, 6 AAA).
## THREE comparisons, log2FC = first / second:  TAA vs Control (TAA / Control), AAA vs Control (AAA / Control), TAA vs AAA (TAA / AAA)
##
## WHAT IS DONE
##   1. cells per patient       a patient enters a comparison with >= 5 cells of the group; >= 3 such patients on each side
##   2. low-expression filter   a gene is tested with >= 3 counts in >= 3 patients
##   3. smiDE applied           a gene is removed when it is at risk of segmentation error in BOTH tissues compared: the neighbouring cells
##                              of other types express it at least as strongly as the cell type itself (overlap ratio >= 1)
##      without smiDE           no gene is removed for segmentation risk
##   4. one fit, read twice     DESeq2 is fitted once per comparison, on all expressed genes: log2FC and p-value of a gene are the same
##                              with and without smiDE; only the list of genes tested, and so padj, differ
##   5. reported                padj < 0.05 = significant; 0.05 <= padj < 0.10 = "suggestive", always kept apart
##
## PART 1 same cell state (clusters a to n) | PART 2 same cell type | PART 3 patients of ONE condition split in two (null check)
##
## OUTPUT <out_dir>/
##   1_Same_cell_state/<comparison>/<cluster>_<code>/   2_Same_celltype/<comparison>/<cell type>/
##      <comparison> = TAA_vs_Control, AAA_vs_Control, TAA_vs_AAA
##      volcano_side_by_side.tiff      with smiDE applied | without smiDE, same axes
##      comparison_smiDE_vs_without.csv  the genes with padj < 0.10 in either version, and what smiDE changed
##      all_genes.csv (every gene, padj of every version)  samples.csv  lncRNAs_of_interest.csv  PCA.tiff  dds.RDS  pseudobulk_raw_counts.csv
##      smiDE_applied/  no_smiDE/   significant.csv suggestive.csv table_shown.csv dotplot.tiff
##   3_Within_condition/<condition>/combination_<k>/<group>/   tables only
##   de_index.csv  DE_results.xlsx  DE_overview_n_genes_<comparison>.tiff  parameters.csv  sessionInfo.txt  00_overview/
## RUN: source("Combined_Control_TAA_and_AAA_Script6_DE_smiDE_applied_vs_without_smiDE_200counts.R", echo = TRUE)
## =============================================================================

## ---- de-setup
suppressPackageStartupMessages({
  library(data.table); library(Matrix); library(ggplot2); library(DESeq2)
})

run_name   <- "Combined_Control_TAA_and_AAA_200counts"
study      <- run_name
res_dir    <- Sys.getenv("DE_RES_DIR", "/Volumes/Untitled 2/Celltyping_Dec/Combined_Control_200counts_minus08_set2_TAA_and_AAA_200counts")   # <- change here: results folder of the combined run
n_dir      <- file.path(res_dir, "N14")
ct_dir     <- file.path(n_dir, "Celltyping_Results")
comb_file  <- file.path(res_dir, "00_combined_object", paste0(run_name, ".RDS"))
out_dir    <- Sys.getenv("DE_RESULTS_DIR", "/Users/maryamuhabilausman/Desktop/ST_Quato/DE/Combined_200/version2")   # <- change here: where the results of this script go
old_dir    <- Sys.getenv("DE_OUT_DIR", "/Users/maryamuhabilausman/Desktop/ST_Quato/Combined/200counts_celltyping/DE_Combined_Control_TAA_AAA_200counts_24_Dec")   # <- change here: the results folder of Script5 (read only)

cohorts  <- c("Control", "TAA", "AAA")
patients <- list(Control = paste0("C", 1:7),
                 TAA     = paste0("TAA", 1:6),
                 AAA     = c("AAA2", "AAA38", "AAA40", "AAA45", "AAA46", "AAA48"))
comparisons <- list(TAA_vs_Control = c(test = "TAA", ref = "Control"),             # log2FC = TAA / Control
                    AAA_vs_Control = c(test = "AAA", ref = "Control"),             # log2FC = AAA / Control
                    TAA_vs_AAA     = c(test = "TAA", ref = "AAA"))                 # log2FC = TAA / AAA
cmp_label <- function(cmp) sub("_vs_", " vs ", cmp)
## the TAA sections, as in Script5: section 01 = TAA1 ... 06 = TAA6   <- change here if a section is another patient
section_patient <- c(TAA_S1_sec01 = "TAA1", TAA_S1_sec02 = "TAA2", TAA_S1_sec03 = "TAA3",
                     TAA_S1_sec04 = "TAA4", TAA_S1_sec05 = "TAA5", TAA_S1_sec06 = "TAA6")
sample_sheet     <- file.path(out_dir, "sample_sheet.csv")                        # optional; else that of Script5, if there is one
if (!file.exists(sample_sheet)) sample_sheet <- file.path(old_dir, "sample_sheet.csv")
max_missing_frac <- 0.01
celltype_order   <- c("Smooth muscle cells", "Endothelial cells", "Fibroblasts", "Macrophages", "T cells", "Plasma cells")

## ---- de-settings
## THE SETTINGS: change them here only
min_cells_per_sample      <- 5       # a patient enters a comparison with >= 5 cells of the group
min_samples_per_condition <- 3       # PART 1, 2: >= 3 such patients in EACH condition (do not go below 3)
min_samples_per_group_rnd <- 2       # PART 3: >= 2 such patients in each group
expr_min_count            <- 3       # a gene is tested with >= 3 counts ...
expr_min_patients         <- 3       # ... in >= 3 patients (any condition: the filter does not look at the condition)
overlap_ratio_cut         <- 1       # smiDE: overlap ratio >= 1 = at risk of segmentation error
padj_cut                  <- 0.05    # significant
padj_suggestive           <- 0.10    # suggestive: 0.05 <= padj < 0.10
p_nominal                 <- 0.05

## the two versions of every comparison, shown side by side
filters <- c(smiDE_applied = "with smiDE applied", no_smiDE = "without smiDE")

n_top_table <- 20; n_dot_sig <- 15; n_label <- 15; dot_cap <- 15; dpi <- 300
lnc_genes   <- c("LINC02398", "AC005332.9", "AC024901.1-1", "AC024901.1-2", "AC024901.1-3")
lnc_colour  <- "darkgreen"

## smiDE overlap ratios: read from <old_dir>/Overlap_ratio, where they were saved, not computed again; if they are
## missing or were made with other cell-type names, they are computed (package smiDE; can take a while) and saved in <out_dir>/Overlap_ratio
overlap_radius_mm <- 0.05
recompute_overlap <- FALSE
px_size_um        <- 0.12028

## PART 3
rand_seed  <- 2026
n_random   <- 3
rand_size  <- c(Control = 4, TAA = 3, AAA = 3)
rand_fixed <- list(Control = list(c("C3", "C4", "C5", "C6")))
rand_apart <- list(AAA = c("AAA45", "AAA38"))

rna        <- "RNA"
ctrl_regex <- "^(Negative|NegPrb|Neg|SystemControl|FalseCode)"
safe_name  <- function(s) gsub("_+$", "", gsub("^_+", "", gsub("[^A-Za-z0-9+]+", "_", s)))
fmt        <- function(n) format(n, big.mark = ",", scientific = FALSE, trim = TRUE)
pick_col   <- function(nms, cands) { h <- nms[match(tolower(cands), tolower(nms))]; h <- h[!is.na(h)]; if (length(h)) h[1] else NA_character_ }
`%||%`     <- function(a, b) if (is.null(a)) b else a

## ---- de-checks
need <- c("openxlsx", "SeuratObject")
miss <- need[!vapply(need, requireNamespace, TRUE, quietly = TRUE)]
if (length(miss)) stop("not installed: ", paste(miss, collapse = ", "))
stopifnot("the combined object is missing - run Script4 first" = file.exists(comb_file),
          "the clustering N14 is missing" = file.exists(file.path(n_dir, "cells_cluster.csv")),
          "Table2_cell_types.csv is missing - run the cell typing of Script4 first" = file.exists(file.path(ct_dir, "Table2_cell_types.csv")))
ov_dir <- file.path(out_dir, "Overlap_ratio"); ovw_dir <- file.path(out_dir, "00_overview")
for (d in c(out_dir, ov_dir, ovw_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
message("clustering: ", n_dir, "\nresults:    ", out_dir)


## =============================================================================
## STEP 1: THE CELLS, THEIR CLUSTER, CELL TYPE AND CELL STATE, THEIR CONDITION AND PATIENT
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

## the names of the cell typing: Cluster, Cell type (SMC1 ...), Cell type (full name), Cell State
t2 <- fread(file.path(ct_dir, "Table2_cell_types.csv"))
setnames(t2, c("Cluster", "Cell type", "Cell type (full name)", "Cell State"), c("cluster", "code", "cell_type", "cell_state"), skip_absent = TRUE)
stopifnot("Table2_cell_types.csv needs the columns Cluster, Cell type, Cell type (full name), Cell State" =
            all(c("cluster", "code", "cell_type", "cell_state") %in% names(t2)))
t2[, cluster := as.character(cluster)]
if (!setequal(t2$cluster, unique(cells$cluster)))
  stop("clusters of cells_cluster.csv (", paste(sort(unique(cells$cluster)), collapse = " "), ") differ from Table2_cell_types.csv (",
       paste(sort(t2$cluster), collapse = " "), ")")
fwrite(t2[order(cluster), .(Cluster = cluster, `Cell type` = code, `Cell type (full name)` = cell_type, `Cell State` = cell_state)],
       file.path(ovw_dir, "Table2_cell_types.csv"))
if (file.exists(file.path(ct_dir, "Table1_genes_per_cluster.csv")))
  file.copy(file.path(ct_dir, "Table1_genes_per_cluster.csv"), file.path(ovw_dir, "Table1_genes_per_cluster.csv"), overwrite = TRUE)
cells <- merge(cells, t2[, .(cluster, cell_type, code, cell_state)], by = "cluster")
cells[, state := paste0("Cluster ", cluster, " | ", code, " | ", cell_state)]   # how a cell state is named on the page

## the cell types (PART 2) and the cell states, one per cluster (PART 1), in the order of the page: a to n
ct_all    <- unique(cells$cell_type)
celltypes <- c(intersect(celltype_order, ct_all), sort(setdiff(ct_all, celltype_order)))
states    <- unique(cells[, .(cluster, code, cell_type, cell_state, state)])[order(cluster)]
message(nrow(states), " cell states (clusters ", paste(states$cluster, collapse = ", "), ") and ", length(celltypes),
        " cell types (", paste(celltypes, collapse = ", "), ") are compared")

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
## the patient of every cell, from its tissue section ("C3", "Control | C3", "Control_C3", "C03", "TAA_TAA2", "AAA_AAA45" all name the patient)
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
  cells[section %in% names(section_patient), patient := unname(section_patient[section])]   # sections named by hand (TAA)
}
sp <- cells[, .(n_cells = .N), by = .(cohort, section, patient)]
sp[, ok := !is.na(patient) & patient != "<ambiguous>" & mapply(function(p, k) p %in% patients[[k]], patient, cohort)]
if (any(!sp$ok)) {
  fwrite(sp[, .(cohort, section, n_cells, patient)], file.path(out_dir, "sample_sheet_TEMPLATE.csv"))
  stop("the tissue sections ", paste(sp[ok == FALSE, paste0(cohort, ": ", section)], collapse = ", "), " name no listed patient.\n",
       "Fill in the 'patient' column of ", file.path(out_dir, "sample_sheet_TEMPLATE.csv"), ", save it as sample_sheet.csv, and run again.")
}
pt_tab <- cells[, .(sections = paste(unique(section), collapse = ", "), n_cells = .N), by = .(condition = cohort, patient)]
pt_tab <- pt_tab[order(match(condition, cohorts), match(patient, unlist(patients)))]
print(pt_tab)
missing_p <- setdiff(unlist(patients), pt_tab$patient)
if (length(missing_p)) warning("patients listed but not found: ", paste(missing_p, collapse = ", "))
fwrite(pt_tab, file.path(ovw_dir, "patients.csv"))
cell_patient <- setNames(cells$patient, cells$cell_id)
cell_cohort  <- setNames(cells$cohort, cells$cell_id)

## ---- de-groups-found
## how many cells of every cluster in each condition, and in how many patients there are enough of them
ct_found <- dcast(cells[, .N, by = .(cluster, code, cell_type, cell_state, cohort)],
                  cluster + code + cell_type + cell_state ~ cohort, value.var = "N", fill = 0)
for (k in cohorts) if (!k %in% names(ct_found)) ct_found[, (k) := 0L]
setcolorder(ct_found, c("cluster", "code", "cell_type", "cell_state", cohorts))
fwrite(ct_found[order(cluster)], file.path(ovw_dir, "cells_per_cluster_per_condition.csv"))
per_pat <- rbind(cells[, .(level = "cell state", group = state, cohort, patient)],
                 cells[, .(level = "cell type", group = cell_type, cohort, patient)])
per_pat <- per_pat[, .N, by = .(level, group, cohort, patient)]
fwrite(dcast(per_pat, level + group ~ patient, value.var = "N", fill = 0), file.path(ovw_dir, "cells_per_group_per_patient.csv"))
enough <- per_pat[N >= min_cells_per_sample, .(n = .N), by = .(level, group, cohort)]
enough <- dcast(enough, level + group ~ cohort, value.var = "n", fill = 0)
grid_ <- rbind(data.table(level = "cell state", group = states$state), data.table(level = "cell type", group = celltypes))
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
  x <- cells[cohort == tag, .(cell_id, lab = cell_type, section, x, y)]
  lab_now <- setNames(x$lab, x$cell_id)
  if (!recompute_overlap) for (g in c(f, file.path(old_dir, "Overlap_ratio", basename(f)))) if (file.exists(g)) {
    z <- readRDS(g)
    if (identical(z$labels, lab_now)) { message("  reading ", g); return(z$res) }
    message("  ", g, " was made with other labels - not used")
  }
  for (p in c("smiDE", "RANN")) if (!requireNamespace(p, quietly = TRUE)) stop("the overlap ratios of Script5 were not found in ", old_dir, " and package ", p, " is not installed")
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

## which genes each version tests. The overlap ratio of a gene = its mean in the neighbours of other cell types / its mean in the cell type.
##   smiDE applied: ratio < 1 in at least one of the tissues compared (removed when >= 1 in both);  without smiDE: every gene
## A gene not detected in the cell type has no finite ratio and counts as at risk in that condition.
## conds = the two conditions compared; in PART 3 all three, so that every gene tested in PARTS 1 and 2 is checked.
gene_filter <- function(lab, conds) {
  g <- data.table(gene = rownames(counts))
  for (k in conds) {
    r <- ov[[k]][label %in% lab, .(target, ratio = as.numeric(ratio))]
    r[!is.finite(ratio), ratio := Inf]
    set(g, j = paste0("overlap_ratio_", k), value = r$ratio[match(g$gene, r$target)])
  }
  ok <- sapply(conds, function(k) { v <- g[[paste0("overlap_ratio_", k)]]; !is.na(v) & v < overlap_ratio_cut })
  g[, `:=`(smiDE_applied = rowSums(ok) >= 1, no_smiDE = TRUE)][]
}


## =============================================================================
## STEP 3: ONE COMPARISON: ONE PSEUDOBULK DESeq2 FIT, READ WITH AND WITHOUT smiDE
## =============================================================================
## ---- de-volcano
## two panels with the same axes: with smiDE applied | without smiDE. Triangles = genes that smiDE removes
volcano_pair <- function(tabs, ttl, sub0, test_lab, ref_lab, f) {
  show <- names(filters)[1:2]
  d <- rbindlist(lapply(show, function(v) if (is.null(tabs[[v]])) NULL else copy(tabs[[v]])[!is.na(pvalue)][, version := v]), fill = TRUE)
  if (!nrow(d)) return(invisible(NULL))
  lev <- c(paste0("padj < ", padj_cut, ", higher"), paste0("padj < ", padj_suggestive, ", higher"), paste0("p < ", p_nominal, " only, higher"),
           paste0("padj < ", padj_cut, ", lower"), paste0("padj < ", padj_suggestive, ", lower"), paste0("p < ", p_nominal, " only, lower"), "not different")
  cols <- setNames(c("#8E0B1D", "#E0523F", "#F6BDB1", "#0B2A6B", "#3F7FCC", "#B5CFEE", "grey80"), lev)
  d[, tier := fcase(!is.na(padj) & padj < padj_cut, 1L, !is.na(padj) & padj < padj_suggestive, 2L, pvalue < p_nominal, 3L, default = 7L)]
  d[, grp := factor(lev[fifelse(tier == 7L, 7L, tier + fifelse(log2FoldChange > 0, 0L, 3L))], levels = lev)]
  d[, nlp := -log10(pmax(pvalue, 1e-300))][, shp := fifelse(smiDE_applied, "kept when smiDE is applied", "removed when smiDE is applied (possible neighbour signal)")]
  strip <- vapply(show, function(v) { x <- d[version == v]
    sprintf("%s\n%s genes tested | padj < %s: %d higher, %d lower | padj %s-%s: %d", filters[[v]], fmt(NROW(tabs[[v]])), padj_cut,
            x[tier == 1L & log2FoldChange > 0, .N], x[tier == 1L & log2FoldChange < 0, .N], padj_cut, padj_suggestive, x[tier == 2L, .N]) }, "")
  d[, panel := factor(strip[version], levels = strip)]
  lnc_d <- d[gene %in% lnc_on]
  lab <- d[!gene %in% lnc_on & tier < 7L][order(pvalue), head(.SD, n_label), by = panel]
  p <- ggplot(d[order(-tier)], aes(log2FoldChange, nlp)) + geom_point(aes(colour = grp, shape = shp), size = 1.6, alpha = 0.85) +
    facet_wrap(~ panel, nrow = 1, drop = FALSE) +
    scale_colour_manual(values = cols, breaks = lev, limits = lev, name = NULL) +
    scale_shape_manual(values = c(16, 17), breaks = c("kept when smiDE is applied", "removed when smiDE is applied (possible neighbour signal)"),
                       limits = c("kept when smiDE is applied", "removed when smiDE is applied (possible neighbour signal)"), name = NULL) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
    geom_hline(yintercept = -log10(p_nominal), linetype = "dotted", colour = "grey40") +
    labs(title = ttl, subtitle = paste0(sub0, "\ndotted line: p = ", p_nominal, " | green circles: lncRNAs of interest"),
         x = paste0("log2 fold change (", test_lab, " / ", ref_lab, "): right = higher in ", test_lab, ", left = higher in ", ref_lab), y = "-log10 p-value") +
    guides(colour = guide_legend(nrow = 2, byrow = FALSE, order = 1, override.aes = list(size = 3, alpha = 1)), shape = guide_legend(nrow = 2, order = 2, override.aes = list(size = 3))) +
    theme_bw(base_size = 13) + theme(panel.grid = element_blank(), plot.title = element_text(face = "bold"), plot.subtitle = element_text(size = 10),
      strip.text = element_text(face = "bold", size = 11), strip.background = element_rect(fill = "grey95"), legend.position = "bottom", legend.box = "vertical")
  if (nrow(lnc_d)) p <- p + geom_point(data = lnc_d, shape = 21, size = 3.6, stroke = 1.2, colour = lnc_colour, fill = NA)
  rep_ok <- requireNamespace("ggrepel", quietly = TRUE)
  txt <- function(dd, col) if (rep_ok) ggrepel::geom_text_repel(data = dd, aes(label = gene), fontface = "bold", size = 3.3, colour = col, max.overlaps = Inf,
                                                                min.segment.length = 0, seed = 42) else
    geom_text(data = dd, aes(label = gene), fontface = "bold", size = 3.3, colour = col, vjust = -0.6)
  if (nrow(lab)) p <- p + txt(lab, "black")
  if (nrow(lnc_d)) p <- p + txt(lnc_d, lnc_colour)
  ggsave(f, p, width = 15, height = 8.5, dpi = dpi, device = "tiff", compression = "lzw", bg = "white")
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
    up <- head(ns[log2FoldChange > 0][order(pvalue)], 10)$gene; dn <- head(ns[log2FoldChange < 0][order(pvalue)], 10)$gene
    kind <- "no significant gene: the 10 smallest p-values per direction (none significant)"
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
  draw_dot(d, G, length(ord), sum(cond == ref_lab), ttl, kind, f)
}
## the drawing: d = values (x, row, z, pct), G = genes in order with their block, K = patients, n_ref = reference patients
draw_dot <- function(d, G, K, n_ref, ttl, kind, f) {
  r <- rle(G$block); e <- cumsum(r$lengths); s <- e - r$lengths + 1
  xcol <- ifelse(G$gene %in% lnc_on, lnc_colour, "black")
  p <- ggplot(d, aes(x, row)) +
    geom_point(aes(size = pmin(pct, dot_cap), colour = pmax(pmin(z, 2.5), -2.5))) +
    scale_radius(range = c(0, 6), limits = c(0, dot_cap), name = paste0("Percent expressed\n(>= ", dot_cap, "% = max size)")) +
    scale_colour_gradient2(low = "#2166AC", mid = "#D9D9D9", high = "#B2182B", midpoint = 0, limits = c(-2.5, 2.5),
                           name = "Average expression\n(scaled z across patients)") +
    scale_x_continuous(breaks = G$x, labels = G$gene, expand = expansion(add = 0.6)) +
    annotate("text", x = (s + e) / 2, y = K + 0.9, label = ifelse(r$lengths <= 3, sub(" ", "\n", r$values), r$values), fontface = "bold", size = 3.4, vjust = 0, lineheight = 0.85,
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
## DESeq2 on the pseudobulk counts. Size factors: median of ratios when >= 50 genes are detected in every patient, else "poscounts"
## (made for sparse counts). If the dispersion trend cannot be fitted: a constant trend, then the gene-wise estimates.
fit_deseq <- function(pb, coldata) {
  dds <- DESeqDataSetFromMatrix(pb, coldata, design = ~ condition)
  sft <- if (sum(rowSums(pb == 0) == 0) >= 50) "ratio" else "poscounts"
  dds <- estimateSizeFactors(dds, type = sft)
  try_ <- function(expr) tryCatch(suppressWarnings(suppressMessages(expr)), error = function(e) e)
  fit <- try_(DESeq(dds, quiet = TRUE)); how <- "parametric or local trend"
  if (inherits(fit, "error")) { fit <- try_(DESeq(dds, quiet = TRUE, fitType = "mean")); how <- "constant trend" }
  if (inherits(fit, "error")) { fit <- try_({ x <- estimateDispersionsGeneEst(dds); dispersions(x) <- mcols(x)$dispGeneEst; nbinomWaldTest(x) }); how <- "gene-wise dispersions" }
  list(dds = fit, how = paste0("size factors: ", sft, "; dispersion: ", how))
}

p1_store <- list()      # PART 1 results per comparison and cluster, to see which cell states support a PART 2 gene

run_de <- function(sel, cond_of, test_lab, ref_lab, test_tag, ref_tag, pats, odir, what, gfilt, min_samples, info, plots = TRUE, members = NULL) {
  unlink(odir, recursive = TRUE); dir.create(odir, recursive = TRUE, showWarnings = FALSE)
  st <- rbind(data.table(condition = test_lab, patient = pats$test), data.table(condition = ref_lab, patient = pats$ref))
  st[, n_cells := as.integer(table(factor(cell_patient[sel], levels = patient))[patient])]
  st[is.na(n_cells), n_cells := 0L][, included := n_cells >= min_cells_per_sample]
  st[, total_counts := vapply(patient, function(p) sum(counts[, sel[cell_patient[sel] == p], drop = FALSE]), 0)]
  fwrite(st, file.path(odir, "samples.csv"))
  n_t <- st[included == TRUE & condition == test_lab, .N]; n_r <- st[included == TRUE & condition == ref_lab, .N]
  base <- cbind(info, data.table(test = test_lab, ref = ref_lab, n_patients_test = n_t, n_patients_ref = n_r,
                                 n_cells_test = sum(st[included == TRUE & condition == test_lab]$n_cells),
                                 n_cells_ref  = sum(st[included == TRUE & condition == ref_lab]$n_cells),
                                 n_genes_panel = nrow(counts), n_expressed = NA_integer_, fit = NA_character_))
  empty <- data.table(n_removed_smiDE = NA_integer_, n_genes_tested = NA_integer_, n_significant = NA_integer_, n_up = NA_integer_, n_down = NA_integer_,
                      n_suggestive = NA_integer_, n_sugg_up = NA_integer_, n_sugg_down = NA_integer_, n_nominal = NA_integer_, pct_nominal = NA_real_,
                      n_sig_flagged = NA_integer_, genes_up = "", genes_down = "", lnc_significant = "")
  rel <- if (startsWith(odir, out_dir)) substring(odir, nchar(out_dir) + 2L) else odir
  skip <- function(why) { writeLines(c(why, "", capture.output(print(st))), file.path(odir, "SKIPPED_why.txt")); message("  not tested: ", why)
    rbindlist(lapply(names(filters), function(v) cbind(base, data.table(filter = v), empty, data.table(status = why, dir = rel)))) }
  if (n_t < min_samples || n_r < min_samples)
    return(skip(sprintf("too few patients: %d %s and %d %s with >= %d cells (>= %d needed on each side)", n_t, test_lab, n_r, ref_lab, min_cells_per_sample, min_samples)))
  keep_s <- st[included == TRUE, patient]; sel <- sel[cell_patient[sel] %in% keep_s]
  f  <- factor(cell_patient[sel], levels = keep_s)
  pb <- as.matrix(counts[, sel, drop = FALSE] %*% Matrix::t(Matrix::fac2sparse(f))); colnames(pb) <- keep_s; storage.mode(pb) <- "integer"
  fwrite(data.table(gene = rownames(pb), pb), file.path(odir, "pseudobulk_raw_counts.csv"))
  is_t <- st[match(keep_s, patient), condition] == test_lab
  coldata <- data.frame(condition = factor(ifelse(is_t, "test", "ref"), levels = c("ref", "test")), row.names = keep_s)
  expr_g <- rowSums(pb >= expr_min_count) >= expr_min_patients
  base[, n_expressed := sum(expr_g)]
  if (sum(expr_g) < 10) return(skip(sprintf("too few counts: only %d genes have >= %d counts in >= %d patients", sum(expr_g), expr_min_count, expr_min_patients)))
  ft <- fit_deseq(pb[expr_g, , drop = FALSE], coldata); dds <- ft$dds
  if (inherits(dds, "error")) return(skip(paste0("DESeq2 could not fit these samples (", conditionMessage(dds), ")")))
  base[, fit := ft$how]; saveRDS(dds, file.path(odir, "dds.RDS"))
  gi <- gfilt[match(rownames(dds), gene)]
  ## the results of one version: its genes only, Benjamini-Hochberg over those genes
  res_of <- function(ok) {
    if (!any(ok)) return(NULL)
    r <- tryCatch(DESeq2::results(dds[ok, ], contrast = c("condition", "test", "ref"), alpha = padj_cut, independentFiltering = sum(ok) >= 200),
                  error = function(e) DESeq2::results(dds[ok, ], contrast = c("condition", "test", "ref"), alpha = padj_cut, independentFiltering = FALSE))
    data.table(gene = rownames(r), as.data.frame(r))
  }
  nrm <- counts(dds, normalized = TRUE); g <- rownames(dds)
  c_t <- sel[cond_of[sel] == test_lab]; c_r <- sel[cond_of[sel] == ref_lab]
  extra <- data.table(gene = g, lncRNA_of_interest = g %in% lnc_on, m_t = rowMeans(nrm[, is_t, drop = FALSE]), m_r = rowMeans(nrm[, !is_t, drop = FALSE]),
                      p_t = round(100 * Matrix::rowMeans(counts[g, c_t, drop = FALSE] > 0), 2), p_r = round(100 * Matrix::rowMeans(counts[g, c_r, drop = FALSE] > 0), 2))
  setnames(extra, c("m_t", "m_r", "p_t", "p_r"), c(paste0("mean_norm_", c(test_tag, ref_tag)), paste0("pct_cells_", c(test_tag, ref_tag))))
  for (cn in grep("^overlap_ratio_", names(gi), value = TRUE)) set(extra, j = cn, value = round(gi[[cn]], 3))
  extra <- cbind(extra, gi[, .(smiDE_applied)])
  tabs <- lapply(setNames(nm = names(filters)), function(v) { r <- res_of(gi[[v]])
    if (is.null(r)) return(NULL)
    x <- merge(r, extra, by = "gene", sort = FALSE); setorder(x, padj, pvalue, na.last = TRUE); x })
  full <- tabs$no_smiDE
  ## PART 2: the cell states (clusters of the group) in which the gene changes in the same direction with p < 0.05
  if (!is.null(members)) {
    p1c <- p1_store[[info$comparison]]
    sup <- rbindlist(lapply(intersect(members, names(p1c)), function(k) p1c[[k]][!is.na(pvalue) & pvalue < p_nominal, .(gene, k = k, up = log2FoldChange > 0)]))
    add_sup <- function(x) { if (is.null(x)) return(x); if (!nrow(sup)) return(x[, same_change_in_clusters := ""][])
      s <- merge(x[, .(gene, up = log2FoldChange > 0)], sup, by = c("gene", "up"))[, .(cl = paste(sort(k), collapse = ", ")), by = gene]
      x[, same_change_in_clusters := s$cl[match(gene, s$gene)]][is.na(same_change_in_clusters), same_change_in_clusters := ""][] }
    tabs <- lapply(tabs, add_sup); full <- tabs$no_smiDE
  } else if (info$part == "1_Same_cell_state") p1_store[[info$comparison]][[info$cluster]] <<- full[, .(gene, log2FoldChange, pvalue)]
  ## every gene, with the padj of every version (NA = removed by that version)
  allg <- copy(full); setnames(allg, "padj", "padj_no_smiDE")
  set(allg, j = "padj_smiDE_applied", value = if (is.null(tabs$smiDE_applied)) NA_real_ else tabs$smiDE_applied$padj[match(allg$gene, tabs$smiDE_applied$gene)])
  if (plots && requireNamespace("apeglm", quietly = TRUE)) {
    sh <- tryCatch(suppressMessages(suppressWarnings(lfcShrink(dds, coef = "condition_test_vs_ref", type = "apeglm", quiet = TRUE))), error = function(e) NULL)
    if (!is.null(sh)) allg[, log2FC_shrunk_apeglm := sh$log2FoldChange[match(gene, rownames(sh))]]
  }
  fwrite(allg, file.path(odir, "all_genes.csv"))
  lt <- function(x, cut) !is.na(x) & x < cut
  cmp <- allg[lt(padj_smiDE_applied, padj_suggestive) | lt(padj_no_smiDE, padj_suggestive)]
  cmp[, what_smiDE_changes := fcase(
    smiDE_applied == FALSE, "found only without smiDE: smiDE removes this gene (possible neighbour signal)",
    lt(padj_smiDE_applied, padj_cut) & lt(padj_no_smiDE, padj_cut), "significant in both",
    lt(padj_smiDE_applied, padj_cut), "significant only with smiDE (fewer genes to correct for)",
    lt(padj_no_smiDE, padj_cut), "significant only without smiDE (padj just above the cut-off with smiDE)",
    default = "suggestive only")]
  fwrite(cmp[order(pvalue)], file.path(odir, "comparison_smiDE_vs_without.csv"))
  ## the lncRNAs of interest
  lnc <- merge(data.table(gene = lnc_genes), allg[, .(gene, baseMean, log2FoldChange, pvalue, padj_smiDE_applied, padj_no_smiDE, smiDE_applied)], by = "gene", all.x = TRUE, sort = FALSE)
  lnc[, note := fcase(!gene %in% rownames(counts), "not on the panel", is.na(smiDE_applied), "not tested: too few counts",
                      smiDE_applied == FALSE, "tested only without smiDE", default = "tested in both")]
  fwrite(lnc[match(lnc_genes, gene)], file.path(odir, "lncRNAs_of_interest.csv"))
  rows <- lapply(names(filters), function(v) {
    x <- tabs[[v]]; vd <- file.path(odir, v); dir.create(vd, showWarnings = FALSE)
    if (is.null(x)) return(cbind(base, data.table(filter = v), copy(empty)[, `:=`(n_removed_smiDE = nrow(full), n_genes_tested = 0L)],
                                 data.table(status = "no gene left after the smiDE filter", dir = rel)))
    sig <- x[lt(padj, padj_cut)]; sug <- x[lt(padj, padj_suggestive) & !lt(padj, padj_cut)]; nom <- x[!is.na(pvalue) & pvalue < p_nominal][order(pvalue)]
    shown <- if (nrow(sig) + nrow(sug)) rbind(copy(sig)[, tier := "significant"], copy(sug)[, tier := "suggestive"]) else
      if (nrow(nom)) copy(nom)[, tier := "p < 0.05 only"] else head(x[!is.na(pvalue)][order(pvalue)], n_top_table)[, tier := "smallest p-values"]
    fwrite(sig, file.path(vd, "significant.csv")); fwrite(sug, file.path(vd, "suggestive.csv")); fwrite(shown, file.path(vd, "table_shown.csv"))
    if (plots)
      dot_plot_de(sel, x, st, test_lab, ref_lab, paste0(what, ": ", test_lab, " vs ", ref_lab, " | ", filters[[v]]), file.path(vd, "dotplot.tiff"))
    n_p <- sum(!is.na(x$pvalue))
    out <- cbind(base, data.table(filter = v, n_removed_smiDE = nrow(full) - nrow(x), n_genes_tested = nrow(x), n_significant = nrow(sig),
      n_up = sum(sig$log2FoldChange > 0), n_down = sum(sig$log2FoldChange < 0), n_suggestive = nrow(sug), n_sugg_up = sum(sug$log2FoldChange > 0),
      n_sugg_down = sum(sug$log2FoldChange < 0), n_nominal = nrow(nom), pct_nominal = round(100 * nrow(nom) / max(n_p, 1), 1),
      n_sig_flagged = sum(!sig$smiDE_applied), genes_up = paste(sig[log2FoldChange > 0, gene], collapse = ", "), genes_down = paste(sig[log2FoldChange < 0, gene], collapse = ", "),
      lnc_significant = paste(sig[lncRNA_of_interest == TRUE, gene], collapse = ", "), status = "done", dir = rel))
    attr(out, "tab") <- if (nrow(sig) + nrow(sug)) shown else NULL
    message(sprintf("  %-14s %s genes tested | padj < %s: %d | suggestive: %d", v, fmt(nrow(x)), padj_cut, nrow(sig), nrow(sug)))
    out
  })
  if (plots) {
    sub0 <- sprintf("pseudobulk DESeq2, one sample = one patient | %d %s vs %d %s patients | %s vs %s cells | same fit in both panels",
                    sum(is_t), test_lab, sum(!is_t), ref_lab, fmt(length(c_t)), fmt(length(c_r)))
    volcano_pair(tabs, paste0(what, ": ", test_lab, " vs ", ref_lab), sub0, test_lab, ref_lab, file.path(odir, "volcano_side_by_side.tiff"))
    pc <- tryCatch({ vsd <- varianceStabilizingTransformation(dds, blind = TRUE); plotPCA(vsd, intgroup = "condition", ntop = min(500, nrow(dds)), returnData = TRUE) }, error = function(e) NULL)
    if (!is.null(pc)) { pv <- round(100 * attr(pc, "percentVar"), 1); pc$condition <- ifelse(pc$condition == "test", test_lab, ref_lab)
      p <- ggplot(pc, aes(PC1, PC2, colour = condition)) + geom_point(size = 3.5) + geom_text(aes(label = name), vjust = -1, size = 3.2, fontface = "bold", show.legend = FALSE) +
        scale_colour_manual(values = setNames(c("firebrick", "navy"), c(test_lab, ref_lab)), name = NULL) + scale_y_continuous(expand = expansion(mult = 0.12)) +
        labs(title = paste0(what, ": pseudobulk PCA of the patients"), x = paste0("PC1 (", pv[1], "%)"), y = paste0("PC2 (", pv[2], "%)")) + theme_classic(base_size = 12)
      ggsave(file.path(odir, "PCA.tiff"), p, width = 7.5, height = 6, dpi = dpi, device = "tiff", compression = "lzw", bg = "white") }
  }
  keep_tab <<- c(keep_tab, setNames(lapply(rows, attr, "tab"), paste(info$part, info$cohort, info$combination, info$group, names(filters), sep = " | ")))
  rbindlist(rows, fill = TRUE)
}
keep_tab <- list()


## =============================================================================
## STEP 4: PART 1 (same cell state) AND PART 2 (same cell type), THE THREE COMPARISONS
## =============================================================================
## ---- de-part12
idx <- list()
for (cmp in names(comparisons)) {
  tst <- comparisons[[cmp]][["test"]]; rf <- comparisons[[cmp]][["ref"]]; pats <- list(test = patients[[tst]], ref = patients[[rf]])
  p1_store[[cmp]] <- list()
  for (i in seq_len(nrow(states))) {
    s <- states[i]; message("PART 1 | ", cmp_label(cmp), " | ", s$state)
    info <- data.table(part = "1_Same_cell_state", cohort = cmp_label(cmp), combination = NA_integer_, comparison = cmp, group = s$state, cluster = s$cluster, code = s$code)
    idx[[length(idx) + 1]] <- run_de(cells[cluster == s$cluster & cohort %in% c(tst, rf), cell_id], cell_cohort, tst, rf, tst, rf, pats,
      file.path(out_dir, "1_Same_cell_state", cmp, safe_name(paste(s$cluster, s$code))), s$state, gene_filter(s$cell_type, c(tst, rf)), min_samples_per_condition, info)
  }
  for (ct in celltypes) {
    message("PART 2 | ", cmp_label(cmp), " | ", ct); mem <- states[cell_type == ct]
    info <- data.table(part = "2_Same_celltype", cohort = cmp_label(cmp), combination = NA_integer_, comparison = cmp, group = ct,
                       cluster = paste(mem$cluster, collapse = ", "), code = paste(mem$code, collapse = " + "))
    idx[[length(idx) + 1]] <- run_de(cells[cell_type == ct & cohort %in% c(tst, rf), cell_id], cell_cohort, tst, rf, tst, rf, pats,
      file.path(out_dir, "2_Same_celltype", cmp, safe_name(ct)), paste0("All ", ct), gene_filter(ct, c(tst, rf)), min_samples_per_condition, info, members = mem$cluster)
  }
}
## the mix of cell states of each cell type in each condition: a PART 2 result can come from it
mix <- cells[, .N, by = .(cell_type, cohort, cluster, code)][, pct := round(100 * N / sum(N), 1), by = .(cell_type, cohort)]
fwrite(dcast(mix, cell_type + cluster + code ~ cohort, value.var = "pct", fill = 0), file.path(ovw_dir, "mix_of_cell_states_pct.csv"))


## =============================================================================
## STEP 5: PART 3, THE NULL CHECK WITH THE SAME SETTINGS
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
  cb <- combos[i]; k <- cb$condition; g1 <- strsplit(cb$group_1, ", ")[[1]]; g2 <- strsplit(cb$group_2, ", ")[[1]]
  cond_g <- setNames(ifelse(cell_patient %in% g1, "Group 1", "Group 2"), names(cell_patient))
  jobs <- c(lapply(seq_len(nrow(states)), function(j) { s <- states[j]; list(group = s$state, sel = cells[cohort == k & cluster == s$cluster, cell_id], lab = s$cell_type, dir = safe_name(paste(s$cluster, s$code))) }),
            lapply(celltypes, function(ct) list(group = paste0("All ", ct), sel = cells[cohort == k & cell_type == ct, cell_id], lab = ct, dir = paste0("All_", safe_name(ct)))))
  for (j in jobs) {
    message("PART 3 | ", k, " ", cb$combination, " | ", j$group)
    info <- data.table(part = "3_Within_condition", cohort = k, combination = cb$combination, comparison = paste0(k, "_group1_vs_group2"), group = j$group, cluster = NA_character_, code = NA_character_,
                       group_1 = cb$group_1, group_2 = cb$group_2)
    idx[[length(idx) + 1]] <- run_de(j$sel, cond_g, "Group 1", "Group 2", "group_1", "group_2", list(test = g1, ref = g2),
      file.path(out_dir, "3_Within_condition", k, paste0("combination_", cb$combination), j$dir), paste(k, j$group), gene_filter(j$lab, cohorts), min_samples_per_group_rnd, info, plots = FALSE)
  }
}


## =============================================================================
## STEP 6: INDEX, WORKBOOK, OVERVIEW PLOT
## =============================================================================
## ---- de-index
index <- rbindlist(idx, fill = TRUE)
fwrite(index, file.path(out_dir, "de_index.csv"))
print(index[part != "3_Within_condition", .(cohort, group, filter, n_patients_test, n_patients_ref, n_genes_tested, n_significant, n_suggestive, pct_nominal, status)], nrows = 200)

hs <- openxlsx::createStyle(textDecoration = "bold", fgFill = "#DDEBF7"); lst <- openxlsx::createStyle(textDecoration = "bold", fgFill = "#C6EFCE", fontColour = "#006100")
risk <- openxlsx::createStyle(fgFill = "#FCE4D6")
wb <- openxlsx::createWorkbook(); used <- c("Summary", "Randomisation")
openxlsx::addWorksheet(wb, "Summary"); openxlsx::writeData(wb, "Summary", index, headerStyle = hs); openxlsx::freezePane(wb, "Summary", firstRow = TRUE)
openxlsx::addWorksheet(wb, "Randomisation"); openxlsx::writeData(wb, "Randomisation", combos, headerStyle = hs)
for (k in names(keep_tab)) {                               # one sheet per comparison and version (significant and suggestive genes)
  sg <- keep_tab[[k]]; if (is.null(sg)) next
  z <- strsplit(k, " | ", fixed = TRUE)[[1]]; v <- z[length(z)]
  if (z[1] == "3_Within_condition") next
  grp <- paste(z[4:(length(z) - 1)], collapse = " | ")
  cab <- c("TAA vs Control" = "TvC", "AAA vs Control" = "AvC", "TAA vs AAA" = "TvA")[[z[2]]]
  id <- if (z[1] == "1_Same_cell_state") { s <- states[state == grp]; paste("1", cab, s$cluster, s$code) } else paste("2", cab, grp)
  nm <- paste0(substr(safe_name(id), 1, 20), if (v == "no_smiDE") "_noSmiDE" else "_smiDE"); nm <- make.unique(c(used, nm), sep = "_")[length(used) + 1]; used <- c(used, nm)
  openxlsx::addWorksheet(wb, nm); openxlsx::writeData(wb, nm, sg, headerStyle = hs); openxlsx::freezePane(wb, nm, firstRow = TRUE)
  if (any(!sg$smiDE_applied)) openxlsx::addStyle(wb, nm, risk, rows = which(!sg$smiDE_applied) + 1, cols = seq_len(ncol(sg)), gridExpand = TRUE)      # orange: removed when smiDE is applied
  if (any(sg$lncRNA_of_interest)) openxlsx::addStyle(wb, nm, lst, rows = which(sg$lncRNA_of_interest) + 1, cols = seq_len(ncol(sg)), gridExpand = TRUE)
}
openxlsx::saveWorkbook(wb, file.path(out_dir, "DE_results.xlsx"), overwrite = TRUE)

## ---- de-overview-plot
for (cmp in names(comparisons)) {                          # one overview plot per comparison
  tst <- comparisons[[cmp]][["test"]]; rf <- comparisons[[cmp]][["ref"]]
  pd <- index[part != "3_Within_condition" & comparison == cmp & status == "done"]
  if (!nrow(pd)) { unlink(file.path(out_dir, paste0("DE_overview_n_genes_", cmp, ".tiff"))); next }
  ## the pale bar holds significant + suggestive genes and lies BEHIND the dark bar (significant), so both start at 0
  pd <- rbind(pd[, .(part, group, filter, tier = "suggestive", dir_ = "higher", n = n_up + n_sugg_up)], pd[, .(part, group, filter, tier = "suggestive", dir_ = "lower", n = -(n_down + n_sugg_down))],
              pd[, .(part, group, filter, tier = "significant", dir_ = "higher", n = n_up)], pd[, .(part, group, filter, tier = "significant", dir_ = "lower", n = -n_down)])
  pd[, key := factor(paste(dir_, tier), levels = c("higher suggestive", "higher significant", "lower suggestive", "lower significant"))]
  pd[, filter := factor(filters[filter], levels = filters[1:2])][, group := factor(group, levels = rev(unique(group)))]
  pd[, part := factor(part, levels = c("1_Same_cell_state", "2_Same_celltype"), labels = c("Same cell state", "Same cell type"))]
  p <- ggplot(pd, aes(n, group, fill = key)) + geom_col(data = pd[tier == "suggestive"], width = 0.75) + geom_col(data = pd[tier == "significant"], width = 0.75) +
    geom_text(data = pd[tier == "significant" & n != 0], aes(label = abs(n)), hjust = ifelse(pd[tier == "significant" & n != 0]$n > 0, 1.15, -0.15), colour = "white", size = 3, fontface = "bold") +
    geom_vline(xintercept = 0) + facet_grid(part ~ filter, scales = "free_y", space = "free_y") +
    scale_fill_manual(values = c("higher suggestive" = "#E89A8B", "higher significant" = "#8E0B1D", "lower suggestive" = "#8FB4DE", "lower significant" = "#0B2A6B"),
                      breaks = c("higher significant", "higher suggestive", "lower significant", "lower suggestive"),
                      labels = paste0(c("higher in ", "higher in ", "lower in ", "lower in "), tst, c(", padj < 0.05", ", padj < 0.10")), name = NULL) +
    scale_x_continuous(trans = scales::pseudo_log_trans(sigma = 1, base = 10), breaks = c(-1000, -100, -10, -1, 0, 1, 10, 100, 1000), labels = abs) +
    labs(title = paste0("Genes that differ between ", tst, " and ", rf, ", with smiDE applied and without smiDE"), subtitle = "number in the bar = significant genes (padj < 0.05)", x = paste0("number of genes, log scale (left = lower in ", tst, ", right = higher in ", tst, ")"), y = NULL) +
    theme_bw(base_size = 12) + theme(plot.title = element_text(face = "bold"), strip.text = element_text(face = "bold"), legend.position = "bottom")
  ggsave(file.path(out_dir, paste0("DE_overview_n_genes_", cmp, ".tiff")), p, width = 15, height = 3.2 + 0.35 * uniqueN(pd$group), dpi = dpi, device = "tiff", compression = "lzw", bg = "white")
}
## ---- de-parameters
fwrite(data.table(parameter = c("combined object", "clustering", "results folder", "sample", "min_cells_per_sample", "min_samples_per_condition", "min_samples_per_group (PART 3)",
                                "expression filter", "smiDE overlap ratio cut", "smiDE applied", "comparisons", "test", "significant", "suggestive", "randomisation seed"),
                  value = c(comb_file, n_dir, out_dir, "one patient (pseudobulk: summed raw counts)", min_cells_per_sample, min_samples_per_condition, min_samples_per_group_rnd,
                            sprintf(">= %d counts in >= %d patients", expr_min_count, expr_min_patients), overlap_ratio_cut, "a gene is removed when it is at risk in both tissues compared",
                            "TAA vs Control (TAA / Control); AAA vs Control (AAA / Control); TAA vs AAA (TAA / AAA)",
                            "DESeq2 Wald test, ~ condition, one fit on all expressed genes", paste0("padj < ", padj_cut), paste0(padj_cut, " <= padj < ", padj_suggestive), rand_seed)),
       file.path(out_dir, "parameters.csv"))
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
message("Done. Results in ", out_dir, "\nNow render Combined_Control_TAA_and_AAA_200counts_DE_smiDE_applied_vs_without_smiDE.qmd")
