## =============================================================================
## Separate_Control_TAA_AAA_Script6_DE_relaxed_smiDE_vs_without_smiDE_200counts.R
##   Control, TAA and AAA, EACH CELL-TYPED ON ITS OWN: TAA vs Control, AAA vs Control and TAA vs AAA again, with RELAXED settings,
##   each shown twice: smiDE applied | without smiDE
## Lives in, and saves its results to: /Users/maryamuhabilausman/Desktop/ST_Quato/DE/seperate/version2/
## =============================================================================
## All R code of the page Separate_Control_TAA_AAA_200counts_DE_relaxed_smiDE_vs_without_smiDE.qmd: run this first, then render.
## Script5 of the separate cell typings (Separate_Control_TAA_AAA_Script5_Differential_Expression_200counts.R) and its results are NOT
## changed: its folder (old_dir) is only read (smiDE overlap ratios, sample_sheet.csv).
##
## Each tissue was clustered and cell-typed ON ITS OWN: the cluster letters of Control, TAA and AAA are unrelated. The same cell
## state is compared through the matched clusters of state_match (the same table as in Script5).
##
## STILL PSEUDOBULK: the raw counts of all cells of one patient in one group are summed; one sample = one patient (7 Control, 6 TAA, 6 AAA).
## THREE comparisons, log2FC = first / second:  TAA vs Control (TAA / Control), AAA vs Control (AAA / Control), TAA vs AAA (TAA / AAA)
##
## WHAT IS RELAXED, compared with Script5
##   1. cells per patient       a patient enters with >= 5 cells (Script5: 20). Patients with 1-4 cells add noise, not information
##   2. low-expression filter   >= 3 counts in >= 3 patients (was edgeR::filterByExpr with min.count 10, whose cut-off is relative to
##                              the library size and so removes nearly every gene when the pseudobulks are small)
##   3. smiDE filter            relaxed: a gene is removed only if its overlap ratio is >= 1 in BOTH tissues compared (was: in EITHER one)
##   4. one fit, three filters  DESeq2 is fitted ONCE per comparison, on all expressed genes. "smiDE applied" and "without smiDE" use
##                              that same fit: log2FC and p-value of a gene are identical; only the list of genes, and so padj, differ
##   5. a second tier           padj < 0.05 = significant (unchanged); 0.05 <= padj < 0.10 = "suggestive", always reported separately
## NOT relaxed: the patient is the replicate, >= 3 patients on each side, Benjamini-Hochberg correction.
##
## PART 1 same cell state (matched clusters) | PART 2 same cell type (all its clusters) | PART 3 patients of ONE tissue split in two (null check)
##
## OUTPUT <out_dir>/
##   1_Same_cell_state/<comparison>/<shared cell state>/   2_Same_celltype/<comparison>/<cell type>/
##      <comparison> = TAA_vs_Control, AAA_vs_Control, TAA_vs_AAA
##      volcano_side_by_side.tiff      smiDE applied (relaxed) | without smiDE, same axes
##      comparison_smiDE_vs_without.csv  the genes with padj < 0.10 in either version, and what smiDE changed
##      all_genes.csv (every gene, padj of every version)  samples.csv  lncRNAs_of_interest.csv  PCA.tiff  dds.RDS  pseudobulk_raw_counts.csv
##      smiDE_relaxed/  no_smiDE/  smiDE_strict/   significant.csv suggestive.csv table_shown.csv dotplot.tiff
##   3_Within_condition/<tissue>/combination_<k>/<group>/   tables only
##   de_index.csv  DE_results_relaxed.xlsx  DE_overview_n_genes_<comparison>.tiff  parameters.csv  sessionInfo.txt
##   00_overview/   Table2_<tissue>.csv, Table1_<tissue>.csv, shared_cell_states.csv, cell_types_per_tissue.csv, patients.csv,
##                  mix_of_cell_states_pct.csv, patients_with_enough_cells.csv, randomisation_combinations.csv, ...
## RUN: source("Separate_Control_TAA_AAA_Script6_DE_relaxed_smiDE_vs_without_smiDE_200counts.R", echo = TRUE)
## =============================================================================

## ---- de-setup
suppressPackageStartupMessages({
  library(data.table); library(Matrix); library(ggplot2); library(DESeq2); library(yaml)
})

run_name <- "Separate_Control_TAA_AAA_200counts"
study    <- run_name
out_dir  <- Sys.getenv("DE_RELAXED_DIR", "/Users/maryamuhabilausman/Desktop/ST_Quato/DE/seperate/version2")   # <- change here: where the results of this script go
old_dir  <- Sys.getenv("DE_OUT_DIR", "/Users/maryamuhabilausman/Desktop/ST_Quato/DE/seperate/first_version")   # <- change here: the results folder of Script5 (read only)

## the three tissues, each with its OWN clustering and cell typing, and its own QC-filtered object (raw counts)
##   n_dir  : the finished run used by its Script4 (n_dir_use)        ct_dir: its cell typing (Table1, Table2)
##   config + qc_tags: the QC-filtered object, as found by the Script4 / Quality control page; or give in_file directly
tissues <- data.table(
  cohort  = c("Control", "TAA", "AAA"),
  tissue  = c("Non-diseased supra-infrarenal abdominal aorta", "Thoracic aortic aneurysm", "Abdominal aortic aneurysm"),
  n_dir   = c("/Volumes/Untitled 2/Celltyping_Dec/Control/QC03_04_05_06_07_08_minus_one_09_200counts/Results/Control_200counts_minus08_allgenes/N8",
              "/Volumes/Untitled 2/Celltyping_Dec/TAA/QC03_04_05_06_07_08_09_200counts/Results/N14",
              "/Volumes/Untitled 2/Celltyping_Dec/AAA/QC03_04_05_06_07_08_09_200counts/Results/N14"),
  ct_dir  = c("/Volumes/Untitled 2/Celltyping_Dec/Control/QC03_04_05_06_07_08_minus_one_09_200counts/Results/Control_200counts_minus08_allgenes/N8/Celltyping_results",
              "/Volumes/Untitled 2/Celltyping_Dec/TAA/QC03_04_05_06_07_08_09_200counts/Results/N14/Celltyping_Results",
              "/Volumes/Untitled 2/Celltyping_Dec/AAA/QC03_04_05_06_07_08_09_200counts/Results/Celltyping_results"),
  config  = c("/Users/maryamuhabilausman/Desktop/Cosmx_analysis/Unsupervised_clustering_latest/Control/config_Control.yaml",
              "/Users/maryamuhabilausman/Desktop/Cosmx_analysis/Scripts_TAA_Final_Dec_2026/config_TAA.yaml",
              "/Users/maryamuhabilausman/Desktop/Cosmx_analysis/Unsupervised_clustering_latest/AAA/config_AAA.yaml"),   # <- change here
  qc_tags = c("QC03_04_05_06_07_08_minus_one_09_200counts",
              "QC03_04_05_06_07_08_09_200counts",
              "QC03_04_05_06_07_08_09_200counts|QC03_04_05_06_07_08_minus_one_09_200counts"),
  in_file = NA_character_,                                  # <- or the full path of each QC-filtered .RDS (then config is not read)
  script4 = c("Control_Script4_Unsupervised_InSituType_Dec23.R", "TAA_Script4_Unsupervised_InSituType_Dec23.R",
              "AAA_Script4_Unsupervised_InSituType_Dec23.R"))
cohorts <- tissues$cohort


## patients (one tissue section = one patient) and the three comparisons (log2FC = test / ref)
patients <- list(Control = paste0("C", 1:7),
                 TAA     = paste0("TAA", 1:6),
                 AAA     = c("AAA2", "AAA38", "AAA40", "AAA45", "AAA46", "AAA48"))
## TAA tissue sections do not name the patient: they end in sec01 ... sec06 (S1_sec01 in the TAA object, TAA_S1_sec01
## in the combined object). section_patient gives the patient of each ending: sec01 = TAA1 ... sec06 = TAA6
section_patient <- list(TAA = c(sec01 = "TAA1", sec02 = "TAA2", sec03 = "TAA3",
                                sec04 = "TAA4", sec05 = "TAA5", sec06 = "TAA6"))   # <- check: which TAA patient each section is
comparisons <- list(TAA_vs_Control = c(test = "TAA", ref = "Control"),             # log2FC = TAA / Control
                    AAA_vs_Control = c(test = "AAA", ref = "Control"),             # log2FC = AAA / Control
                    TAA_vs_AAA     = c(test = "TAA", ref = "AAA"))                 # log2FC = TAA / AAA
sample_sheet <- file.path(out_dir, "sample_sheet.csv")    # optional; else that of Script5, if there is one
if (!file.exists(sample_sheet)) sample_sheet <- file.path(old_dir, "sample_sheet.csv")
cmp_label <- function(cmp) sub("_vs_", " vs ", cmp)

## ---- state-match
## the same matches as in Script5 (keep the two tables the same)
## THE SAME CELL STATE IN THE THREE SEPARATE CELL TYPINGS. One row per shared cell state: its cell type (Table 2,
## "Cell type (full name)"), the cluster letter that carries it in each tissue's OWN cell typing (NA = this tissue has
## no such cluster), and the markers the match rests on (from the evidence of each Script4). The script stops if a
## cluster named here is not of that cell type in its Table 2, so the matches cannot be applied to another clustering.
state_match <- data.table(
  shared_state = c("Contractile SMCs", "Stressed SMCs", "VWF+ ECs", "Microvascular ECs", "SFRP2+ adventitial fibroblasts",
                   "NOTCH3+ CSPG4+ pericytes", "Plasma cells (IgG+ IgA+ JCHAIN+)"),
  cell_type    = c("Smooth muscle cells", "Smooth muscle cells", "Endothelial cells", "Endothelial cells", "Fibroblasts",
                   "Pericytes", "Plasma cells"),
  Control      = c("c", "d", "e", "h", "a", "b", NA),
  TAA          = c("c", NA,  "g", NA,  "j", NA,  "e"),
  AAA          = c("h", "j", "b", "c", "k", "n", "m"),
  basis        = c(
    "the canonical contractile SMC programme, the strongest SMC set of each run: MYH11, ACTA2, CDH13, ITGA1 (Control c); MYH11, ACTA2, ITGA8, CARMN, TPM2 (TAA c); ACTA2, TAGLN, CARMN, DMD, CACNA1C (AAA h)",
    "SMC genes with a stress programme of mitochondrial, ubiquitin and heat-shock genes leading FindAllMarkers: COX1, COX2, NDUFA3, KRT18, HSPB1, UBB (Control d); UBB, HSPE1, NEAT1, NDUFA3 (AAA j). No TAA cluster carries it",
    "the main VWF+ endothelial cluster of each run: VWF, PECAM1, EMCN, MMRN1, PLVAP, ADGRL4 (Control e); VWF, LIFR, NOS3, PLVAP, ADGRL4 (TAA g); VWF, PECAM1, MMRN1, NOS3, TEK (AAA b)",
    "endothelial genes of small vessels: TEK, ERG, KDR, PALMD, DOCK9 (Control h); EMCN, PLVAP, TIE1, PALMD, PTPRM (AAA c). TAA k (KDR+ heat-shock ECs) is not matched: its only FindAllMarkers genes are heat-shock genes",
    "SFRP2 with adventitial and matrix fibroblast genes: SFRP2, MFAP5, MXRA8, PMP22, F3 (Control a); SFRP2, DCN, LUM, FBLN1, LAMB1 (TAA j); SFRP2, LAMB1, BOC, LOX, GAS1, SCARA5 (AAA k). AAA a (inflammatory fibroblasts) is not matched",
    "the mural-cell genes NOTCH3 and CSPG4: NOTCH3, CSPG4, PDE1C, ADGRL3 (Control b); CSPG4, NOTCH3, NDUFA4L2, COX4I2, ITGA7 (AAA n). No TAA cluster carries it",
    "immunoglobulin and plasma-cell genes: IGHG1/2, IGHA1, JCHAIN, MZB1, XBP1 (TAA e); IGHG1/2, IGHA1, JCHAIN, MZB1, XBP1 (AAA m). No Control cluster carries it"))

## the order of the cell types (Table 2, "Cell type (full name)")
celltype_order <- c("Smooth muscle cells", "Endothelial cells", "Fibroblasts", "Pericytes", "Macrophages", "T cells", "B cells", "Plasma cells")

## ---- de-settings
## THE RELAXED SETTINGS: change them here only
min_cells_per_sample      <- 5       # a patient enters a comparison with >= 5 cells of the group
min_samples_per_condition <- 3       # PART 1, 2: >= 3 such patients in EACH condition (do not go below 3)
min_samples_per_group_rnd <- 2       # PART 3: >= 2 such patients in each group
expr_min_count            <- 3       # a gene is tested with >= 3 counts ...
expr_min_patients         <- 3       # ... in >= 3 patients (any condition: the filter does not look at the condition)
overlap_ratio_cut         <- 1       # smiDE: overlap ratio >= 1 = at risk. A higher number (2) relaxes the filter further
padj_cut                  <- 0.05    # significant
padj_suggestive           <- 0.10    # suggestive: 0.05 <= padj < 0.10
p_nominal                 <- 0.05

## the versions of every comparison (the first two are shown side by side; the third is given in the tables for reference)
filters <- c(smiDE_relaxed = "smiDE applied (relaxed)", no_smiDE = "without smiDE", smiDE_strict = "smiDE applied (strict, rule of Script5)")

n_top_table <- 20; n_dot_sig <- 15; n_label <- 15; dot_cap <- 15; dpi <- 300
lnc_genes   <- c("LINC02398", "AC005332.9", "AC024901.1-1", "AC024901.1-2", "AC024901.1-3")
lnc_colour  <- "darkgreen"

## smiDE overlap ratios: those of Script5 are read (<old_dir>/Overlap_ratio), not computed again; if they are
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

if (nzchar(Sys.getenv("DE_TEST_SETTINGS"))) source(Sys.getenv("DE_TEST_SETTINGS"))   # testing only: replaces the paths above

need <- c("openxlsx", "SeuratObject")
miss <- need[!vapply(need, requireNamespace, TRUE, quietly = TRUE)]
if (length(miss)) stop("not installed: ", paste(miss, collapse = ", "))
for (i in seq_len(nrow(tissues))) {
  if (!file.exists(file.path(tissues$n_dir[i], "cells_cluster.csv"))) stop(tissues$cohort[i], ": the clustering is missing: ", tissues$n_dir[i])
  if (!file.exists(file.path(tissues$ct_dir[i], "Table2_cell_types.csv")))
    stop(tissues$cohort[i], ": Table2_cell_types.csv is missing - run the cell typing of ", tissues$script4[i], " first (", tissues$ct_dir[i], ")")
}
## the QC-filtered object of each tissue: <paths: qc_counts_dir>/<QC combination>/seurat_QC_filtered_removed_<QC combination>.RDS
find_input <- function(config, qc_tags) {
  cfg  <- read_yaml(config, fileEncoding = "UTF-8")
  tags <- strsplit(qc_tags, "|", fixed = TRUE)[[1]]
  f    <- file.path(cfg$paths$qc_counts_dir, tags, paste0("seurat_QC_filtered_removed_", tags, ".RDS"))
  hit  <- which(file.exists(f))
  if (!length(hit)) stop("QC-filtered object not found; looked for:\n  ", paste(f, collapse = "\n  "))
  f[hit[1]]
}
for (i in seq_len(nrow(tissues))) if (is.na(tissues$in_file[i])) set(tissues, i, "in_file", find_input(tissues$config[i], tissues$qc_tags[i]))
stopifnot("a QC-filtered object is missing" = all(file.exists(tissues$in_file)))
ov_dir <- file.path(out_dir, "Overlap_ratio"); ovw_dir <- file.path(out_dir, "00_overview")
for (d in c(out_dir, ov_dir, ovw_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
print(tissues[, .(cohort, n_dir, ct_dir, in_file)])



## =============================================================================
## STEP 1: THE CELLS OF EACH TISSUE, THEIR OWN CLUSTER, CELL TYPE AND CELL STATE, AND THEIR PATIENT
## =============================================================================
## ---- de-labels
cells_l <- list(); t2_l <- list()
for (i in seq_len(nrow(tissues))) {
  k  <- tissues$cohort[i]
  cc <- fread(file.path(tissues$n_dir[i], "cells_cluster.csv"))
  idc <- pick_col(names(cc), c("cell_id", "cell", "cellID", "cell_ID")); scc <- pick_col(names(cc), c("section", "section_id"))
  t2 <- fread(file.path(tissues$ct_dir[i], "Table2_cell_types.csv"))
  setnames(t2, c("Cluster", "Cell type", "Cell type (full name)", "Cell State"), c("cluster", "code", "cell_type", "cell_state"), skip_absent = TRUE)
  stopifnot("Table2_cell_types.csv needs the columns Cluster, Cell type, Cell type (full name), Cell State" =
              all(c("cluster", "code", "cell_type", "cell_state") %in% names(t2)))
  t2[, cluster := as.character(cluster)]
  if (!setequal(t2$cluster, unique(as.character(cc$cluster))))
    stop(k, ": the clusters of cells_cluster.csv differ from its Table2_cell_types.csv - is the cell typing of this run?")
  fwrite(t2[order(cluster), .(Cluster = cluster, `Cell type` = code, `Cell type (full name)` = cell_type, `Cell State` = cell_state)],
         file.path(ovw_dir, paste0("Table2_", k, ".csv")))
  t1 <- file.path(tissues$ct_dir[i], "Table1_genes_per_cluster.csv")
  if (file.exists(t1)) file.copy(t1, file.path(ovw_dir, paste0("Table1_", k, ".csv")), overwrite = TRUE)
  t2_l[[k]] <- t2[, cohort := k]
  cells_l[[k]] <- data.table(cohort = k, cell_id = as.character(cc[[idc]]), cluster = as.character(cc$cluster),
                             section = if (!is.na(scc)) as.character(cc[[scc]]) else NA_character_,
                             x_plot = if ("x_plot" %in% names(cc)) as.numeric(cc$x_plot) else NA_real_,
                             y_plot = if ("y_plot" %in% names(cc)) as.numeric(cc$y_plot) else NA_real_)
}
t2_all <- rbindlist(t2_l)
cells  <- rbindlist(cells_l); rm(cells_l)
cells  <- merge(cells, t2_all[, .(cohort, cluster, code, cell_type, cell_state)], by = c("cohort", "cluster"))
cells[, uid := paste0(cohort, "::", cell_id)]                     # cell names of the three runs kept apart
cells[, label := paste0(cohort, " ", cluster, " | ", code, " | ", cell_state)]   # how a cluster is named on the page
t2_all[, label := paste0(cohort, " ", cluster, " | ", code, " | ", cell_state)]

## the matches: every cluster named in state_match must exist and be of the named cell type in its own Table 2
sm_long <- melt(state_match[, c("shared_state", "cell_type", cohorts), with = FALSE], id.vars = c("shared_state", "cell_type"),
                variable.name = "cohort", value.name = "cluster", variable.factor = FALSE)[!is.na(cluster)]
sm_long <- merge(sm_long, t2_all[, .(cohort, cluster, code, t2_cell_type = cell_type, cell_state, label)], by = c("cohort", "cluster"), all.x = TRUE)
bad <- sm_long[is.na(code) | t2_cell_type != cell_type]
if (nrow(bad)) stop("state_match names clusters that are not of the named cell type in their Table 2:\n",
                    paste(capture.output(print(bad[, .(shared_state, cohort, cluster, expected = cell_type, in_Table2 = t2_cell_type, cell_state)])), collapse = "\n"))
sm_long[, cohort := factor(cohort, levels = cohorts)]; setorder(sm_long, shared_state, cohort); sm_long[, cohort := as.character(cohort)]
shared_tab <- copy(state_match)
for (k in cohorts) shared_tab[, (paste0(k, "_cluster")) := { m <- sm_long[cohort == k]; m$label[match(shared_state, m$shared_state)] }]
## the comparisons possible for each row of a table with one column per tissue (NA = absent in that tissue)
comp_text <- function(d, none = "none") vapply(seq_len(nrow(d)), function(j) {
  ok <- vapply(comparisons, function(cm) !is.na(d[[cm[["test"]]]][j]) && !is.na(d[[cm[["ref"]]]][j]), TRUE)
  if (any(ok)) paste(cmp_label(names(comparisons)[ok]), collapse = "; ") else none }, "")
shared_tab[, comparisons := comp_text(shared_tab)]
fwrite(shared_tab[, c("shared_state", "cell_type", paste0(cohorts, "_cluster"), "comparisons", "basis"), with = FALSE],
       file.path(ovw_dir, "shared_cell_states.csv"))
## the clusters of each tissue not matched to another tissue
unmatched <- t2_all[!paste(cohort, cluster) %in% sm_long[, paste(cohort, cluster)], .(cohort, cluster, code, cell_type, cell_state)]
fwrite(unmatched, file.path(ovw_dir, "clusters_not_matched.csv"))

## the cell types of each tissue (PART 2)
ct_all    <- unique(t2_all$cell_type)
celltypes <- c(intersect(celltype_order, ct_all), sort(setdiff(ct_all, celltype_order)))
ct_tab <- dcast(t2_all[, .(clusters = paste0(cluster, " (", code, ")", collapse = ", ")), by = .(cell_type, cohort)], cell_type ~ cohort, value.var = "clusters")
for (k in cohorts) { if (!k %in% names(ct_tab)) ct_tab[, (k) := NA_character_] }
ct_tab <- ct_tab[match(celltypes, cell_type), c("cell_type", cohorts), with = FALSE]
ct_tab[, comparisons := comp_text(ct_tab, "none (in one tissue only)")]
fwrite(ct_tab, file.path(ovw_dir, "cell_types_per_tissue.csv"))
print(shared_tab[, c("shared_state", paste0(cohorts, "_cluster"), "comparisons"), with = FALSE])
print(ct_tab)

## ---- de-counts
## the raw counts of every clustered cell, read from the QC-filtered object of its own tissue
suppressPackageStartupMessages(library(SeuratObject))
id_forms <- function(old, slide) {
  base <- sub(paste0("^", slide, "_"), "", old)
  unique(list(old, base, paste0(slide, "_", base), paste0(slide, ":", base), paste0(base, "_", slide), paste0(tolower(slide), "_", base)))
}
cnt_l <- list(); match_log <- list(); cells[, `:=`(obj_id = NA_character_, x = NA_real_, y = NA_real_)]
for (i in seq_len(nrow(tissues))) {
  k <- tissues$cohort[i]
  message("reading the QC-filtered object of ", k, ": ", tissues$in_file[i])
  obj <- readRDS(tissues$in_file[i])
  nl  <- tryCatch(length(SeuratObject::Layers(obj[[rna]], search = "counts")), error = function(e) 1L)
  if (nl > 1) obj <- SeuratObject::JoinLayers(obj, assay = rna)
  m  <- SeuratObject::LayerData(obj, assay = rna, layer = "counts"); md <- obj[[]]; rm(obj); invisible(gc())
  ik <- which(cells$cohort == k)
  forms <- id_forms(colnames(m), k)
  hits  <- vapply(forms, function(v) sum(cells$cell_id[ik] %in% v), 0)
  v     <- forms[[which.max(hits)]]
  jj    <- match(cells$cell_id[ik], v)
  match_log[[k]] <- data.table(tissue = k, clustered = length(ik), in_object = ncol(m), matched = sum(!is.na(jj)))
  if (mean(is.na(jj)) > 0.01) stop(k, ": ", sum(is.na(jj)), " clustered cells are not in the QC-filtered object - wrong object?")
  ok <- !is.na(jj)
  set(cells, ik[ok], "obj_id", colnames(m)[jj[ok]])
  mk <- m[grep(ctrl_regex, rownames(m), invert = TRUE), jj[ok], drop = FALSE]; colnames(mk) <- cells$uid[ik[ok]]
  if (!inherits(mk, "dgCMatrix")) mk <- as(as(mk, "CsparseMatrix"), "dgCMatrix")
  mdk <- md[jj[ok], , drop = FALSE]
  xc <- pick_col(names(mdk), c("x_slide_mm", "CenterX_global_px", "x_global_px", "sdimx")); yc <- pick_col(names(mdk), c("y_slide_mm", "CenterY_global_px", "y_global_px", "sdimy"))
  if (!is.na(xc) && !is.na(yc)) { set(cells, ik[ok], "x", as.numeric(mdk[[xc]])); set(cells, ik[ok], "y", as.numeric(mdk[[yc]])) } else {
    set(cells, ik[ok], "x", cells$x_plot[ik[ok]]); set(cells, ik[ok], "y", cells$y_plot[ik[ok]]) }
  if (anyNA(cells$section[ik[ok]])) { sc <- pick_col(names(mdk), c("section_id", "section", "sample_id")); set(cells, ik[ok], "section", as.character(mdk[[sc]])) }
  cnt_l[[k]] <- mk; rm(m, md, mk, mdk); invisible(gc())
}
match_log <- rbindlist(match_log)[, not_found := clustered - matched]
print(match_log); fwrite(match_log, file.path(ovw_dir, "cells_matched_to_object.csv"))
cells  <- cells[!is.na(obj_id)]
genes0 <- Reduce(intersect, lapply(cnt_l, rownames))
if (any(vapply(cnt_l, function(x) length(setdiff(rownames(x), genes0)), 0) > 0)) warning("the three objects do not hold the same genes: only the ", length(genes0), " shared genes are used")
counts <- do.call(cbind, lapply(cnt_l, function(x) x[genes0, , drop = FALSE])); rm(cnt_l); invisible(gc())
counts <- counts[, cells$uid, drop = FALSE]
stopifnot("counts are not integers - RAW counts needed" = all(counts@x == round(counts@x)))
message(fmt(nrow(counts)), " genes (control probes removed) x ", fmt(ncol(counts)), " cells of the three tissues")
lnc_tab <- data.table(lncRNA = lnc_genes, on_panel = lnc_genes %in% rownames(counts))
lnc_on  <- lnc_tab[on_panel == TRUE, lncRNA]
fwrite(lnc_tab, file.path(ovw_dir, "lncRNAs_of_interest_on_panel.csv"))

## ---- de-patients
## the patient of every cell, from its tissue section ("C3", "Control_C3", "AAA_AAA45" name the patient; TAA by section_patient)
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
  cells[, patient := ss$patient[match(paste(cohort, section), paste(ss$cohort, ss$section))]]
} else {
  cells[, patient := NA_character_]
  for (k in cohorts) cells[cohort == k, patient := map_to_patient(section, patients[[k]])]
  for (k in names(section_patient)) {                                 # sections named by their ending (secNN)
    end_ <- tolower(sub("^.*?(sec[0-9]+)$", "\\1", cells$section, ignore.case = TRUE, perl = TRUE))
    hit_ <- cells$cohort == k & end_ %in% names(section_patient[[k]])
    cells[hit_, patient := unname(section_patient[[k]][end_[hit_]])]
  }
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
print(pt_tab); fwrite(pt_tab, file.path(ovw_dir, "patients.csv"))
cell_patient <- setNames(cells$patient, cells$uid)
cell_cohort  <- setNames(cells$cohort, cells$uid)

## ---- de-groups-found
## the groups compared and, for each, the patients with enough cells in each tissue
groups <- rbind(sm_long[, .(level = "cell state", group = shared_state, cohort, key = paste(cohort, cluster), cell_type)],
                unique(cells[, .(level = "cell type", group = cell_type, cohort, key = paste(cohort, cell_type), cell_type)]))
cells[, key_state := paste(cohort, cluster)][, key_type := paste(cohort, cell_type)]
per_pat <- rbind(merge(groups[level == "cell state"], cells[, .(key = key_state, patient)], by = "key", allow.cartesian = TRUE),
                 merge(groups[level == "cell type"],  cells[, .(key = key_type,  patient)], by = "key", allow.cartesian = TRUE))
per_pat <- per_pat[, .N, by = .(level, group, cohort, patient)]
fwrite(dcast(per_pat, level + group ~ patient, value.var = "N", fill = 0), file.path(ovw_dir, "cells_per_group_per_patient.csv"))
## per group and tissue: the patients with enough cells (NA = this tissue has no such cluster or cell type)
en_l <- unique(groups[, .(level, group, cohort)])
en_l <- merge(en_l, per_pat[N >= min_cells_per_sample, .(n = .N), by = .(level, group, cohort)], by = c("level", "group", "cohort"), all.x = TRUE)
en_l[is.na(n), n := 0L]
enough <- dcast(en_l, level + group ~ cohort, value.var = "n")
for (k in cohorts) if (!k %in% names(enough)) enough[, (k) := NA_integer_]
for (cmp in names(comparisons)) { t_ <- comparisons[[cmp]][["test"]]; r_ <- comparisons[[cmp]][["ref"]]
  enough[, (cmp) := fifelse(is.na(get(t_)) | is.na(get(r_)), "not compared (state or cell type missing in a tissue)",
                     fifelse(get(t_) >= min_samples_per_condition & get(r_) >= min_samples_per_condition, "tested", "too few patients"))] }
enough <- enough[order(level, match(group, c(state_match$shared_state, celltypes)))]
fwrite(enough, file.path(ovw_dir, "patients_with_enough_cells.csv"))
print(enough)
## the mix of cell states of each cell type in each tissue (its own clusters): a PART 2 result can come from it
mix <- cells[, .N, by = .(cell_type, cohort, cluster, code, cell_state)][, pct := round(100 * N / sum(N), 1), by = .(cell_type, cohort)]
mix[, shared_state := sm_long$shared_state[match(paste(cohort, cluster), sm_long[, paste(cohort, cluster)])]]
fwrite(mix[order(match(cell_type, celltypes), match(cohort, cohorts), cluster)], file.path(ovw_dir, "mix_of_cell_states_pct.csv"))


## =============================================================================
## STEP 2: THE smiDE SEGMENTATION-ERROR FILTER (overlap ratio per tissue, neighbours = other cell types of its own cell typing)
## =============================================================================
## ---- de-overlap
run_overlap <- function(tag) {
  f <- file.path(ov_dir, paste0("overlap_", tag, "_r", overlap_radius_mm, "mm.RDS"))
  x <- cells[cohort == tag, .(cell_id = uid, lab = cell_type, section, x, y)]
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
##   strict : ratio < 1 in EVERY condition compared (Script5);  relaxed: ratio < 1 in AT LEAST ONE of them;  without smiDE: every gene
## A gene not detected in the cell type has no finite ratio and counts as at risk in that condition.
## conds = the two tissues compared; in PART 3 every tissue that has the cell type, so that every gene tested in PARTS 1 and 2 is checked.
gene_filter <- function(lab, conds) {
  g <- data.table(gene = rownames(counts))
  for (k in conds) {
    r <- ov[[k]][label %in% lab, .(target, ratio = as.numeric(ratio))]
    r[!is.finite(ratio), ratio := Inf]
    set(g, j = paste0("overlap_ratio_", k), value = r$ratio[match(g$gene, r$target)])
  }
  ok <- sapply(conds, function(k) { v <- g[[paste0("overlap_ratio_", k)]]; !is.na(v) & v < overlap_ratio_cut })
  g[, `:=`(smiDE_relaxed = rowSums(ok) >= 1, no_smiDE = TRUE, smiDE_strict = rowSums(ok) == length(conds))][]
}


## =============================================================================
## STEP 3: ONE COMPARISON: ONE PSEUDOBULK DESeq2 FIT, READ WITH AND WITHOUT smiDE
## =============================================================================
## ---- de-volcano
## two panels with the same axes: smiDE applied (relaxed) | without smiDE. Triangles = genes that the relaxed smiDE filter removes
volcano_pair <- function(tabs, ttl, sub0, test_lab, ref_lab, f) {
  show <- names(filters)[1:2]
  d <- rbindlist(lapply(show, function(v) copy(tabs[[v]])[!is.na(pvalue)][, version := v]), fill = TRUE)
  if (!nrow(d)) return(invisible(NULL))
  lev <- c(paste0("padj < ", padj_cut, ", higher"), paste0("padj < ", padj_suggestive, ", higher"), paste0("p < ", p_nominal, " only, higher"),
           paste0("padj < ", padj_cut, ", lower"), paste0("padj < ", padj_suggestive, ", lower"), paste0("p < ", p_nominal, " only, lower"), "not different")
  cols <- setNames(c("#8E0B1D", "#E0523F", "#F6BDB1", "#0B2A6B", "#3F7FCC", "#B5CFEE", "grey80"), lev)
  d[, tier := fcase(!is.na(padj) & padj < padj_cut, 1L, !is.na(padj) & padj < padj_suggestive, 2L, pvalue < p_nominal, 3L, default = 7L)]
  d[, grp := factor(lev[fifelse(tier == 7L, 7L, tier + fifelse(log2FoldChange > 0, 0L, 3L))], levels = lev)]
  d[, nlp := -log10(pmax(pvalue, 1e-300))][, shp := fifelse(smiDE_relaxed, "kept by relaxed smiDE", "removed by relaxed smiDE (possible neighbour signal)")]
  strip <- vapply(show, function(v) { x <- d[version == v]
    sprintf("%s\n%s genes tested | padj < %s: %d higher, %d lower | padj %s-%s: %d", filters[[v]], fmt(nrow(tabs[[v]])), padj_cut,
            x[tier == 1L & log2FoldChange > 0, .N], x[tier == 1L & log2FoldChange < 0, .N], padj_cut, padj_suggestive, x[tier == 2L, .N]) }, "")
  d[, panel := factor(strip[version], levels = strip)]
  lnc_d <- d[gene %in% lnc_on]
  lab <- d[!gene %in% lnc_on & tier < 7L][order(pvalue), head(.SD, n_label), by = panel]
  p <- ggplot(d[order(-tier)], aes(log2FoldChange, nlp)) + geom_point(aes(colour = grp, shape = shp), size = 1.6, alpha = 0.85) +
    facet_wrap(~ panel, nrow = 1, drop = FALSE) +
    scale_colour_manual(values = cols, breaks = lev, limits = lev, name = NULL) +
    scale_shape_manual(values = c(16, 17), breaks = c("kept by relaxed smiDE", "removed by relaxed smiDE (possible neighbour signal)"),
                       limits = c("kept by relaxed smiDE", "removed by relaxed smiDE (possible neighbour signal)"), name = NULL) +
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
  K <- length(ord); n_ref <- sum(cond == ref_lab)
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

p1_store <- list()      # PART 1 results per comparison and shared cell state, to see which matched states support a PART 2 gene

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
  extra <- cbind(extra, gi[, .(smiDE_relaxed, smiDE_strict)])
  tabs <- lapply(setNames(nm = names(filters)), function(v) { r <- res_of(gi[[v]])
    if (is.null(r)) return(NULL)
    x <- merge(r, extra, by = "gene", sort = FALSE); setorder(x, padj, pvalue, na.last = TRUE); x })
  full <- tabs$no_smiDE
  ## PART 2: the matched cell states of the cell type (PART 1) in which the gene changes in the same direction with p < 0.05
  if (!is.null(members)) {
    p1c <- p1_store[[info$comparison]]
    sup <- rbindlist(lapply(intersect(members, names(p1c)), function(k) p1c[[k]][!is.na(pvalue) & pvalue < p_nominal, .(gene, k = k, up = log2FoldChange > 0)]))
    add_sup <- function(x) { if (is.null(x)) return(x); if (!nrow(sup)) return(x[, same_change_in_clusters := ""][])
      s <- merge(x[, .(gene, up = log2FoldChange > 0)], sup, by = c("gene", "up"))[, .(cl = paste(sort(k), collapse = ", ")), by = gene]
      x[, same_change_in_clusters := s$cl[match(gene, s$gene)]][is.na(same_change_in_clusters), same_change_in_clusters := ""][] }
    tabs <- lapply(tabs, add_sup); full <- tabs$no_smiDE
  } else if (info$part == "1_Same_cell_state") p1_store[[info$comparison]][[info$group]] <<- full[, .(gene, log2FoldChange, pvalue)]
  ## every gene, with the padj of every version (NA = removed by that version)
  allg <- copy(full); setnames(allg, "padj", "padj_no_smiDE")
  for (v in c("smiDE_relaxed", "smiDE_strict")) set(allg, j = paste0("padj_", v), value = if (is.null(tabs[[v]])) NA_real_ else tabs[[v]]$padj[match(allg$gene, tabs[[v]]$gene)])
  if (plots && requireNamespace("apeglm", quietly = TRUE)) {
    sh <- tryCatch(suppressMessages(suppressWarnings(lfcShrink(dds, coef = "condition_test_vs_ref", type = "apeglm", quiet = TRUE))), error = function(e) NULL)
    if (!is.null(sh)) allg[, log2FC_shrunk_apeglm := sh$log2FoldChange[match(gene, rownames(sh))]]
  }
  fwrite(allg, file.path(odir, "all_genes.csv"))
  lt <- function(x, cut) !is.na(x) & x < cut
  cmp <- allg[lt(padj_smiDE_relaxed, padj_suggestive) | lt(padj_no_smiDE, padj_suggestive)]
  cmp[, what_smiDE_changes := fcase(
    smiDE_relaxed == FALSE, "found only without smiDE: smiDE removes this gene (possible neighbour signal)",
    lt(padj_smiDE_relaxed, padj_cut) & lt(padj_no_smiDE, padj_cut), "significant in both",
    lt(padj_smiDE_relaxed, padj_cut), "significant only with smiDE (fewer genes to correct for)",
    lt(padj_no_smiDE, padj_cut), "significant only without smiDE (padj just above the cut-off with smiDE)",
    default = "suggestive only")]
  fwrite(cmp[order(pvalue)], file.path(odir, "comparison_smiDE_vs_without.csv"))
  ## the lncRNAs of interest
  lnc <- merge(data.table(gene = lnc_genes), allg[, .(gene, baseMean, log2FoldChange, pvalue, padj_smiDE_relaxed, padj_no_smiDE, smiDE_relaxed)], by = "gene", all.x = TRUE, sort = FALSE)
  lnc[, note := fcase(!gene %in% rownames(counts), "not on the panel", is.na(smiDE_relaxed), "not tested: too few counts",
                      smiDE_relaxed == FALSE, "tested only without smiDE", default = "tested in both")]
  fwrite(lnc[match(lnc_genes, gene)], file.path(odir, "lncRNAs_of_interest.csv"))
  rows <- lapply(names(filters), function(v) {
    x <- tabs[[v]]; vd <- file.path(odir, v); dir.create(vd, showWarnings = FALSE)
    if (is.null(x)) return(cbind(base, data.table(filter = v), copy(empty)[, `:=`(n_removed_smiDE = nrow(full), n_genes_tested = 0L)],
                                 data.table(status = "no gene left after the smiDE filter", dir = rel)))
    sig <- x[lt(padj, padj_cut)]; sug <- x[lt(padj, padj_suggestive) & !lt(padj, padj_cut)]; nom <- x[!is.na(pvalue) & pvalue < p_nominal][order(pvalue)]
    shown <- if (nrow(sig) + nrow(sug)) rbind(copy(sig)[, tier := "significant"], copy(sug)[, tier := "suggestive"]) else
      if (nrow(nom)) copy(nom)[, tier := "p < 0.05 only"] else head(x[!is.na(pvalue)][order(pvalue)], n_top_table)[, tier := "smallest p-values"]
    fwrite(sig, file.path(vd, "significant.csv")); fwrite(sug, file.path(vd, "suggestive.csv")); fwrite(shown, file.path(vd, "table_shown.csv"))
    if (plots && v != "smiDE_strict")
      dot_plot_de(sel, x, st, test_lab, ref_lab, paste0(what, ": ", test_lab, " vs ", ref_lab, " | ", filters[[v]]), file.path(vd, "dotplot.tiff"))
    n_p <- sum(!is.na(x$pvalue))
    out <- cbind(base, data.table(filter = v, n_removed_smiDE = nrow(full) - nrow(x), n_genes_tested = nrow(x), n_significant = nrow(sig),
      n_up = sum(sig$log2FoldChange > 0), n_down = sum(sig$log2FoldChange < 0), n_suggestive = nrow(sug), n_sugg_up = sum(sug$log2FoldChange > 0),
      n_sugg_down = sum(sug$log2FoldChange < 0), n_nominal = nrow(nom), pct_nominal = round(100 * nrow(nom) / max(n_p, 1), 1),
      n_sig_flagged = sum(!sig$smiDE_relaxed), genes_up = paste(sig[log2FoldChange > 0, gene], collapse = ", "), genes_down = paste(sig[log2FoldChange < 0, gene], collapse = ", "),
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
## STEP 4: PART 1 (same cell state: matched clusters) AND PART 2 (same cell type), THE THREE COMPARISONS
## =============================================================================
## ---- de-part12
idx <- list()
mem_of <- function(st, k) sm_long[shared_state == st & cohort == k]
for (cmp in names(comparisons)) {
  tst <- comparisons[[cmp]][["test"]]; rf <- comparisons[[cmp]][["ref"]]; pats <- list(test = patients[[tst]], ref = patients[[rf]])
  p1_store[[cmp]] <- list()
  for (s in state_match$shared_state) {                                         # PART 1: the matched clusters
    mt <- mem_of(s, tst); mr <- mem_of(s, rf)
    if (!nrow(mt) || !nrow(mr)) next                                            # the state is missing in one tissue
    message("PART 1 | ", cmp_label(cmp), " | ", s)
    info <- data.table(part = "1_Same_cell_state", cohort = cmp_label(cmp), combination = NA_integer_, comparison = cmp, group = s,
                       cell_type = mt$cell_type[1], members_test = mt$label, members_ref = mr$label)
    sel <- cells[(cohort == tst & cluster == mt$cluster) | (cohort == rf & cluster == mr$cluster), uid]
    idx[[length(idx) + 1]] <- run_de(sel, cell_cohort, tst, rf, tst, rf, pats, file.path(out_dir, "1_Same_cell_state", cmp, safe_name(s)), s,
                                     gene_filter(mt$cell_type[1], c(tst, rf)), min_samples_per_condition, info)
  }
  for (ct in celltypes) {                                                       # PART 2: all clusters of one cell type
    mt <- t2_all[cohort == tst & cell_type == ct]; mr <- t2_all[cohort == rf & cell_type == ct]
    if (!nrow(mt) || !nrow(mr)) next
    message("PART 2 | ", cmp_label(cmp), " | ", ct)
    info <- data.table(part = "2_Same_celltype", cohort = cmp_label(cmp), combination = NA_integer_, comparison = cmp, group = ct, cell_type = ct,
                       members_test = paste(mt$label, collapse = " + "), members_ref = paste(mr$label, collapse = " + "))
    idx[[length(idx) + 1]] <- run_de(cells[cohort %in% c(tst, rf) & cell_type == ct, uid], cell_cohort, tst, rf, tst, rf, pats,
                                     file.path(out_dir, "2_Same_celltype", cmp, safe_name(ct)), paste0("All ", ct), gene_filter(ct, c(tst, rf)),
                                     min_samples_per_condition, info, members = state_match[cell_type == ct, shared_state])
  }
}


## =============================================================================
## STEP 5: PART 3, THE NULL CHECK WITH THE SAME RELAXED SETTINGS (the patients of one tissue split in two)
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
compared_ct <- unique(rbindlist(idx, fill = TRUE)[part == "2_Same_celltype", cell_type])
for (i in seq_len(nrow(combos))) {
  cb <- combos[i]; k <- cb$condition; g1 <- strsplit(cb$group_1, ", ")[[1]]; g2 <- strsplit(cb$group_2, ", ")[[1]]
  cond_g <- setNames(ifelse(cell_patient %in% g1, "Group 1", "Group 2"), names(cell_patient))
  mk <- sm_long[cohort == k][!duplicated(cluster)]
  jobs <- c(lapply(seq_len(nrow(mk)), function(j) list(group = mk$label[j], sel = cells[cohort == k & cluster == mk$cluster[j], uid], lab = mk$cell_type[j],
                                                      dir = safe_name(paste(mk$cluster[j], mk$code[j])))),
            lapply(intersect(compared_ct, t2_all[cohort == k, cell_type]), function(ct) list(group = paste0("All ", ct), sel = cells[cohort == k & cell_type == ct, uid],
                                                                                             lab = ct, dir = paste0("All_", safe_name(ct)))))
  for (j in jobs) {
    message("PART 3 | ", k, " ", cb$combination, " | ", j$group)
    info <- data.table(part = "3_Within_condition", cohort = k, combination = cb$combination, comparison = paste0(k, "_group1_vs_group2"), group = j$group,
                       cell_type = j$lab, members_test = NA_character_, members_ref = NA_character_, group_1 = cb$group_1, group_2 = cb$group_2)
    idx[[length(idx) + 1]] <- run_de(j$sel, cond_g, "Group 1", "Group 2", "group_1", "group_2", list(test = g1, ref = g2),
      file.path(out_dir, "3_Within_condition", k, paste0("combination_", cb$combination), j$dir), paste(k, j$group),
      gene_filter(j$lab, intersect(cohorts, t2_all[cell_type == j$lab, cohort])), min_samples_per_group_rnd, info, plots = FALSE)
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
  if (v == "smiDE_strict" || z[1] == "3_Within_condition") next
  grp <- paste(z[4:(length(z) - 1)], collapse = " | ")
  cab <- c("TAA vs Control" = "TvC", "AAA vs Control" = "AvC", "TAA vs AAA" = "TvA")[[z[2]]]
  id <- paste(if (z[1] == "1_Same_cell_state") "1" else "2", cab, grp)
  nm <- paste0(substr(safe_name(id), 1, 20), if (v == "no_smiDE") "_noSmiDE" else "_smiDE"); nm <- make.unique(c(used, nm), sep = "_")[length(used) + 1]; used <- c(used, nm)
  openxlsx::addWorksheet(wb, nm); openxlsx::writeData(wb, nm, sg, headerStyle = hs); openxlsx::freezePane(wb, nm, firstRow = TRUE)
  if (any(!sg$smiDE_relaxed)) openxlsx::addStyle(wb, nm, risk, rows = which(!sg$smiDE_relaxed) + 1, cols = seq_len(ncol(sg)), gridExpand = TRUE)      # orange: smiDE would remove it
  if (any(sg$lncRNA_of_interest)) openxlsx::addStyle(wb, nm, lst, rows = which(sg$lncRNA_of_interest) + 1, cols = seq_len(ncol(sg)), gridExpand = TRUE)
}
openxlsx::saveWorkbook(wb, file.path(out_dir, "DE_results_relaxed.xlsx"), overwrite = TRUE)

for (cmp in names(comparisons)) {                          # one overview plot per comparison
  tst <- comparisons[[cmp]][["test"]]; rf <- comparisons[[cmp]][["ref"]]
  pd <- index[part != "3_Within_condition" & comparison == cmp & status == "done" & filter != "smiDE_strict"]
  if (!nrow(pd)) { unlink(file.path(out_dir, paste0("DE_overview_n_genes_", cmp, ".tiff"))); next }
  ## the pale bar holds significant + suggestive genes and lies BEHIND the dark bar (significant), so both start at 0
  pd <- rbind(pd[, .(part, group, filter, tier = "suggestive", dir_ = "higher", n = n_up + n_sugg_up)], pd[, .(part, group, filter, tier = "suggestive", dir_ = "lower", n = -(n_down + n_sugg_down))],
              pd[, .(part, group, filter, tier = "significant", dir_ = "higher", n = n_up)], pd[, .(part, group, filter, tier = "significant", dir_ = "lower", n = -n_down)])
  pd[, key := factor(paste(dir_, tier), levels = c("higher suggestive", "higher significant", "lower suggestive", "lower significant"))]
  pd[, filter := factor(filters[filter], levels = filters[1:2])][, group := factor(group, levels = rev(unique(group)))]
  pd[, part := factor(part, levels = c("1_Same_cell_state", "2_Same_celltype"), labels = c("Same cell state (matched clusters)", "Same cell type"))]
  p <- ggplot(pd, aes(n, group, fill = key)) + geom_col(data = pd[tier == "suggestive"], width = 0.75) + geom_col(data = pd[tier == "significant"], width = 0.75) +
    geom_text(data = pd[tier == "significant" & n != 0], aes(label = abs(n)), hjust = ifelse(pd[tier == "significant" & n != 0]$n > 0, 1.15, -0.15), colour = "white", size = 3, fontface = "bold") +
    geom_vline(xintercept = 0) + facet_grid(part ~ filter, scales = "free_y", space = "free_y") +
    scale_fill_manual(values = c("higher suggestive" = "#E89A8B", "higher significant" = "#8E0B1D", "lower suggestive" = "#8FB4DE", "lower significant" = "#0B2A6B"),
                      breaks = c("higher significant", "higher suggestive", "lower significant", "lower suggestive"),
                      labels = paste0(c("higher in ", "higher in ", "lower in ", "lower in "), tst, c(", padj < 0.05", ", padj < 0.10")), name = NULL) +
    scale_x_continuous(trans = scales::pseudo_log_trans(sigma = 1, base = 10), breaks = c(-1000, -100, -10, -1, 0, 1, 10, 100, 1000), labels = abs) +
    labs(title = paste0("Genes that differ between ", tst, " and ", rf, ", with smiDE and without smiDE"), subtitle = "number in the bar = significant genes (padj < 0.05)", x = paste0("number of genes, log scale (left = lower in ", tst, ", right = higher in ", tst, ")"), y = NULL) +
    theme_bw(base_size = 12) + theme(plot.title = element_text(face = "bold"), strip.text = element_text(face = "bold"), legend.position = "bottom")
  ggsave(file.path(out_dir, paste0("DE_overview_n_genes_", cmp, ".tiff")), p, width = 15, height = 3.2 + 0.35 * uniqueN(pd$group), dpi = dpi, device = "tiff", compression = "lzw", bg = "white")
}
fwrite(data.table(parameter = c("design", "results folder", "sample", "min_cells_per_sample", "min_samples_per_condition", "min_samples_per_group (PART 3)",
                                "expression filter", "smiDE overlap ratio cut", "smiDE relaxed", "smiDE strict", "comparisons", "test", "significant", "suggestive", "randomisation seed"),
                  value = c("each tissue clustered and cell-typed on its own; matched cell states compared (state_match)", out_dir, "one patient (pseudobulk: summed raw counts)", min_cells_per_sample, min_samples_per_condition, min_samples_per_group_rnd,
                            sprintf(">= %d counts in >= %d patients", expr_min_count, expr_min_patients), overlap_ratio_cut, "removed if at risk in BOTH tissues compared", "removed if at risk in EITHER tissue compared",
                            "TAA vs Control (TAA / Control); AAA vs Control (AAA / Control); TAA vs AAA (TAA / AAA)",
                            "DESeq2 Wald test, ~ condition, one fit on all expressed genes", paste0("padj < ", padj_cut), paste0(padj_cut, " <= padj < ", padj_suggestive), rand_seed)),
       file.path(out_dir, "parameters.csv"))
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
message("Done. Results in ", out_dir, "\nNow render Separate_Control_TAA_AAA_200counts_DE_relaxed_smiDE_vs_without_smiDE.qmd")


## =============================================================================
## STEP 7: GENE SET ENRICHMENT OF THE TOP 100 GENES (smiDE applied, relaxed) AND EXCEL FILES OF ALL DE RESULTS
## =============================================================================
## Uses only the files that STEPS 4-6 saved, so DESeq2 is not run again. After an earlier full run of this script,
## this step can be run on its own: select from the line "## ---- de-enrichment" to the end of the file and run it.
## Needs (once):  install.packages(c("BiocManager", "openxlsx")); BiocManager::install(c("clusterProfiler", "org.Hs.eg.db"))
##
## ENRICHMENT, per comparison and cell state / cell type (PARTS 1 and 2), smiDE applied (relaxed) only:
##   up   = padj < 0.05 and log2FC >=  0.5, ranked by padj, top 100      down = padj < 0.05 and log2FC <= -0.5, ranked by padj, top 100
##   test = over-representation of GO biological processes (clusterProfiler::enrichGO), Benjamini-Hochberg padj
##   background (universe) = every gene tested in that comparison with smiDE applied (the panel genes that passed the filters)
##   if the top-100 list gives no enrichment in a direction (fewer than 5 genes, or no GO term with padj < 0.05), a RANKED GSEA is run instead
##   (clusterProfiler::gseGO, GO biological processes): every gene tested, ranked by the DESeq2 statistic; up = NES > 0, down = NES < 0
##   saved in <analysis>/smiDE_relaxed/:  top100_up.csv  top100_down.csv  enrichment_GO_BP_up.csv  enrichment_GO_BP_down.csv
##                                        gsea_GO_BP_all.csv  gsea_GO_BP_up.csv  gsea_GO_BP_down.csv (only where the ranked GSEA was used)
##                                        enrichment_up.tiff  enrichment_down.tiff  enrichment_summary.csv
## EXCEL, in <export_dir>:
##   00_Summary_all_analyses.xlsx                                   every analysis, the settings, what each file holds
##   1_Same_cell_state/<comparison>/<cell state>__<comparison>.xlsx  one workbook per comparison and cell state
##   2_Same_celltype/<comparison>/All_<cell type>__<comparison>.xlsx one workbook per comparison and cell type
##   1_Same_cell_state/<comparison>/00_ALL_cell_states__<comparison>.xlsx   2_Same_celltype/<comparison>/00_ALL_cell_types__<comparison>.xlsx
##                                                                  significant and suggestive genes of every analysis, one sheet each
##   3_Within_condition/<condition>/Part3_<condition>_random_splits.xlsx   the null check of PART 3
## ---- de-enrichment
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
if (!exists("run_name"))  run_name  <- "Separate_Control_TAA_AAA_200counts"
if (!exists("out_dir"))   out_dir   <- Sys.getenv("DE_RELAXED_DIR", "/Users/maryamuhabilausman/Desktop/ST_Quato/DE/seperate/version2")   # <- change here: the results of STEPS 4-6
export_dir <- Sys.getenv("DE_EXPORT_DIR", "/Users/maryamuhabilausman/Desktop/ST_Quato/DE/seperate/second_version/Up_to_date_DE_Dec28")   # <- change here: where the Excel files go
if (!exists("filters"))         filters         <- c(smiDE_relaxed = "smiDE applied (relaxed)", no_smiDE = "without smiDE", smiDE_strict = "smiDE applied (strict, rule of Script5)")
if (!exists("padj_cut"))        padj_cut        <- 0.05
if (!exists("padj_suggestive")) padj_suggestive <- 0.10
if (!exists("dpi"))             dpi             <- 300
if (!exists("safe_name"))       safe_name       <- function(s) gsub("_+$", "", gsub("^_+", "", gsub("[^A-Za-z0-9+]+", "_", s)))
if (!exists("fmt"))             fmt             <- function(n) format(n, big.mark = ",", scientific = FALSE, trim = TRUE)

## the enrichment settings: change them here only
enr_lfc       <- 0.5      # |log2FC| >= 0.5 in the direction tested
enr_padj      <- padj_cut # padj < 0.05
enr_top       <- 100      # the top 100 genes by padj
enr_min_genes <- 5        # a list with fewer genes is not tested
enr_ont       <- "BP"     # GO biological processes
enr_term_padj <- 0.05     # terms shown: padj < 0.05
enr_n_show    <- 15       # at most 15 terms per plot (the smallest padj)
enr_gs_size   <- c(10, 500)   # GO terms with 10 to 500 genes of the background
gsea_min_genes <- 15      # ranked GSEA (used only where the top-100 list gives no enrichment): at least 15 genes tested
gsea_seed      <- 2026    # GSEA p-values use permutations: fixed seed, same result every run

need_e <- c("clusterProfiler", "org.Hs.eg.db", "openxlsx")
miss_e <- need_e[!vapply(need_e, requireNamespace, TRUE, quietly = TRUE)]
if (length(miss_e)) stop("not installed: ", paste(miss_e, collapse = ", "),
  "\n  install with:  install.packages(c(\"BiocManager\", \"openxlsx\")); BiocManager::install(c(\"clusterProfiler\", \"org.Hs.eg.db\"))")
stopifnot("no results - run STEPS 1-6 of this script first" = file.exists(file.path(out_dir, "de_index.csv")))
index_e <- fread(file.path(out_dir, "de_index.csv"))
for (cn in c("cluster", "code", "members_test", "members_ref")) if (!cn %in% names(index_e)) index_e[, (cn) := ""]
if (!"comparison" %in% names(index_e)) index_e[, comparison := NA_character_]
index_e[part != "3_Within_condition" & (is.na(comparison) | comparison == ""), comparison := paste0(test, "_vs_", ref)]
index_e[part == "3_Within_condition" & (is.na(comparison) | comparison == ""), comparison := paste0(cohort, "_group1_vs_group2")]
for (cn in intersect(c("cluster", "code", "genes_up", "genes_down", "lnc_significant", "group_1", "group_2", "fit", "members_test", "members_ref"), names(index_e)))
  set(index_e, j = cn, value = fifelse(is.na(index_e[[cn]]), "", as.character(index_e[[cn]])))
cmp_lab   <- function(x) sub("_vs_", " vs ", x)
part_lab  <- c("1_Same_cell_state" = "Same cell state", "2_Same_celltype" = "Same cell type", "3_Within_condition" = "Within one condition (random split of the patients)")
rd        <- function(f) if (file.exists(f) && file.size(f) > 0) fread(f) else data.table()
wrap_term <- function(s, w = 48) vapply(s, function(z) paste(strwrap(z, w), collapse = "\n"), "")

## one over-representation test of GO biological processes (gene symbols, as on the panel)
run_go <- function(genes, universe) {
  r <- tryCatch(suppressMessages(suppressWarnings(clusterProfiler::enrichGO(gene = genes, universe = universe, OrgDb = org.Hs.eg.db::org.Hs.eg.db, keyType = "SYMBOL",
         ont = enr_ont, pAdjustMethod = "BH", pvalueCutoff = 1, qvalueCutoff = 1, minGSSize = enr_gs_size[1], maxGSSize = enr_gs_size[2]))),
         error = function(e) { message("    enrichGO: ", conditionMessage(e)); NULL })
  if (is.null(r)) return(data.table())
  as.data.table(as.data.frame(r))
}

## ranked GSEA of GO biological processes: every gene tested, ranked by the DESeq2 statistic (Count = leading-edge genes)
run_gsea <- function(ag) {
  if (!"stat" %in% names(ag)) ag <- copy(ag)[, stat := sign(log2FoldChange) * -log10(pvalue)]
  rk <- ag[!is.na(stat) & is.finite(stat), .(gene, stat)][order(-stat)][!duplicated(gene)]
  if (nrow(rk) < gsea_min_genes) return(data.table())
  set.seed(gsea_seed)
  r <- tryCatch(suppressMessages(suppressWarnings(clusterProfiler::gseGO(geneList = setNames(rk$stat, rk$gene), OrgDb = org.Hs.eg.db::org.Hs.eg.db, keyType = "SYMBOL",
         ont = enr_ont, minGSSize = enr_gs_size[1], maxGSSize = enr_gs_size[2], pvalueCutoff = 1, pAdjustMethod = "BH", eps = 0, seed = TRUE, verbose = FALSE))),
         error = function(e) { message("    gseGO: ", conditionMessage(e)); NULL })
  if (is.null(r)) return(data.table())
  x <- as.data.table(as.data.frame(r)); if (!nrow(x)) return(data.table())
  x[, Count := lengths(strsplit(core_enrichment, "/", fixed = TRUE))][order(p.adjust, pvalue)]
}

## bars = GO terms, length and number = genes of the list in the term, colour = padj of the term
enr_plot <- function(x, up, ttl, sub, file, xl = "number of genes of the list in the GO term") {
  s <- (if (any(x$p.adjust < enr_term_padj)) x[p.adjust < enr_term_padj] else x)[order(p.adjust, pvalue, -Count)][seq_len(min(.N, enr_n_show))]   # none with padj < 0.05: the smallest p-values
  s[, term := make.unique(wrap_term(Description))][, term := factor(term, levels = rev(term))]
  fill_sc <- if (up) scale_fill_gradient(low = "#1A9641", high = "#D7191C", name = "padj", trans = "log10", limits = c(min(s$p.adjust, 1e-3), 1), labels = function(b) formatC(b, format = "e", digits = 1), guide = guide_colourbar(reverse = TRUE)) else
                     scale_fill_gradient(low = "#08306B", high = "#9ECAE1", name = "padj", trans = "log10", limits = c(min(s$p.adjust, 1e-3), 1), labels = function(b) formatC(b, format = "e", digits = 1), guide = guide_colourbar(reverse = TRUE))
  p <- ggplot(s, aes(Count, term, fill = p.adjust)) + geom_col(width = 0.75, colour = "grey25", linewidth = 0.2) +
    geom_text(aes(label = Count), hjust = -0.3, size = 3.8, fontface = "bold") + fill_sc +
    scale_x_continuous(expand = expansion(mult = c(0, 0.12)), breaks = scales::breaks_pretty()) +
    labs(title = ttl, subtitle = sub, x = xl, y = NULL) +
    theme_classic(base_size = 12) + theme(plot.title = element_text(face = "bold", size = 12.5), plot.subtitle = element_text(size = 9.5), plot.title.position = "plot",
                                          axis.text.y = element_text(size = 10, colour = "black"), legend.key.height = unit(1.1, "cm"))
  ggsave(file, p, width = 11.5, height = max(4.5, 2.6 + 0.42 * nrow(s)) + 0.12 * sum(lengths(regmatches(as.character(s$term), gregexpr("\n", as.character(s$term))))),
         dpi = dpi, device = "tiff", compression = "lzw", bg = "white")
}

ana <- unique(index_e[part != "3_Within_condition" & filter == "smiDE_relaxed" & status == "done", .(part, comparison, group, test, ref, dir)])
message("STEP 7 | gene set enrichment of ", nrow(ana), " analyses (smiDE applied, relaxed)")
for (i in seq_len(nrow(ana))) {
  a <- ana[i]; d <- file.path(out_dir, a$dir); vd <- file.path(d, "smiDE_relaxed"); dir.create(vd, showWarnings = FALSE, recursive = TRUE)
  message("  ", a$part, " | ", cmp_lab(a$comparison), " | ", a$group)
  unlink(file.path(vd, c("enrichment_up.tiff", "enrichment_down.tiff", "gsea_GO_BP_all.csv", "gsea_GO_BP_up.csv", "gsea_GO_BP_down.csv")))
  ag <- rd(file.path(d, "all_genes.csv"))
  if (!nrow(ag) || !"padj_smiDE_relaxed" %in% names(ag)) next
  ag <- ag[smiDE_relaxed == TRUE]                                   # the genes tested with smiDE applied (relaxed)
  universe <- unique(ag$gene)
  summ <- list(); gs <- NULL                                        # gs: the ranked GSEA, run only if a direction needs it
  for (dr in c("up", "down")) {
    sel <- if (dr == "up") ag[!is.na(padj_smiDE_relaxed) & padj_smiDE_relaxed < enr_padj & log2FoldChange >= enr_lfc] else
                           ag[!is.na(padj_smiDE_relaxed) & padj_smiDE_relaxed < enr_padj & log2FoldChange <= -enr_lfc]
    n_pass <- nrow(sel)
    top <- head(sel[order(padj_smiDE_relaxed, pvalue)], enr_top)
    top <- top[, c("gene", "log2FoldChange", "pvalue", "padj_smiDE_relaxed", setdiff(names(top), c("gene", "log2FoldChange", "pvalue", "padj_smiDE_relaxed"))), with = FALSE]
    fwrite(top[, rank_by_padj := .I], file.path(vd, paste0("top100_", dr, ".csv")))
    res <- if (nrow(top) >= enr_min_genes) run_go(top$gene, universe) else data.table()
    if (ncol(res)) fwrite(res, file.path(vd, paste0("enrichment_GO_BP_", dr, ".csv"))) else file.create(file.path(vd, paste0("enrichment_GO_BP_", dr, ".csv")))
    n_go <- if (nrow(res)) as.integer(sub(".*/", "", res$GeneRatio[1])) else NA_integer_
    n_sig <- if (nrow(res)) sum(res$p.adjust < enr_term_padj) else 0L
    side <- if (dr == "up") paste0("higher in ", a$test) else paste0("lower in ", a$test, " (higher in ", a$ref, ")")
    note <- if (nrow(top) < enr_min_genes) sprintf("%d gene%s with padj < %s and log2FC %s %s: too few to test (at least %d needed).", nrow(top), if (nrow(top) == 1) "" else "s",
                                                   enr_padj, if (dr == "up") ">=" else "<=", if (dr == "up") enr_lfc else -enr_lfc, enr_min_genes) else
            sprintf("%d gene%s tested (%s of %d with padj < %s and log2FC %s %s)%s; %d GO term%s with padj < %s.", nrow(top), if (nrow(top) == 1) "" else "s",
                    if (n_pass > enr_top) paste("top", enr_top) else "all", n_pass, enr_padj, if (dr == "up") ">=" else "<=", if (dr == "up") enr_lfc else -enr_lfc,
                    if (!is.na(n_go)) paste0(", ", n_go, " of them in GO") else "", n_sig, if (n_sig == 1) "" else "s", enr_term_padj)
    use_gsea <- nrow(top) < enr_min_genes || n_sig == 0                  # the top-100 list gave no enrichment (too few genes, or no term with padj < 0.05)
    if (!use_gsea)
      enr_plot(res, dr == "up", paste0(a$group, " | ", cmp_lab(a$comparison), "\nGO biological processes of the genes ", side),
               sprintf("smiDE applied (relaxed) | top %d of %d genes with padj < %s and log2FC %s %s, ranked by padj\nbackground: %s genes tested | bar and number = genes of the list in the term | %s",
                       nrow(top), n_pass, enr_padj, if (dr == "up") ">=" else "<=", if (dr == "up") enr_lfc else -enr_lfc, fmt(length(universe)),
                       if (n_sig > 0) sprintf("%d of %d terms with padj < %s shown", min(n_sig, enr_n_show), n_sig, enr_term_padj) else
                         sprintf("NO term with padj < %s: the %d smallest p-values shown, not significant", enr_term_padj, min(nrow(res), enr_n_show))),
               file.path(vd, paste0("enrichment_", dr, ".tiff")))
    method <- "top-100 list"; n_terms <- nrow(res); has_plot <- !use_gsea
    if (use_gsea) {                                                   # no enrichment from the top-100 list: ranked GSEA for this direction
      method <- "ranked GSEA"
      why <- if (nrow(top) < enr_min_genes)
               sprintf("Top-100 list: %d gene%s with padj < %s and log2FC %s %s, too few to test (at least %d needed)", nrow(top), if (nrow(top) == 1) "" else "s",
                       enr_padj, if (dr == "up") ">=" else "<=", if (dr == "up") enr_lfc else -enr_lfc, enr_min_genes) else
               sprintf("Top-100 list: %d genes with padj < %s and log2FC %s %s were tested, but no GO term reached padj < %s", nrow(top),
                       enr_padj, if (dr == "up") ">=" else "<=", if (dr == "up") enr_lfc else -enr_lfc, enr_term_padj)
      why_t <- if (nrow(top) < enr_min_genes) paste0("the top-100 list had fewer than ", enr_min_genes, " genes") else paste0("the top-100 list gave no GO term with padj < ", enr_term_padj)
      if (is.null(gs)) { gs <- run_gsea(ag); if (nrow(gs)) fwrite(gs, file.path(vd, "gsea_GO_BP_all.csv")) }
      gx <- if (nrow(gs)) (if (dr == "up") gs[NES > 0] else gs[NES < 0]) else data.table()
      if (nrow(gx)) fwrite(gx, file.path(vd, paste0("gsea_GO_BP_", dr, ".csv")))
      n_sig <- if (nrow(gx)) sum(gx$p.adjust < enr_term_padj) else 0L; n_terms <- nrow(gx); has_plot <- nrow(gx) > 0
      n_rk <- if ("stat" %in% names(ag)) ag[!is.na(stat) & is.finite(stat), uniqueN(gene)] else ag[!is.na(pvalue), uniqueN(gene)]
      note <- sprintf("%s, so the ranked GSEA is used instead: all %s genes tested, ranked by the DESeq2 statistic; %d GO term%s %s with padj < %s.",
                      why, fmt(n_rk), n_sig, if (n_sig == 1) "" else "s", if (dr == "up") "enriched in the genes higher (NES > 0)" else "enriched in the genes lower (NES < 0)", enr_term_padj)
      if (!nrow(gx)) note <- paste0(note, if (n_rk < gsea_min_genes) sprintf(" Too few genes tested for a GSEA (at least %d needed).", gsea_min_genes) else " No GO term was enriched in this direction.")
      if (nrow(gx) && n_sig == 0)
        note <- paste0(note, " No term reaches padj < ", enr_term_padj, ": the plot shows the ", min(nrow(gx), enr_n_show), " terms with the smallest p-values, none of them significant.")
      if (nrow(gx))
        enr_plot(gx, dr == "up", paste0(a$group, " | ", cmp_lab(a$comparison), "\nRanked GSEA (", why_t, ")\nGO biological processes enriched in the genes ", side),
                 sprintf("smiDE applied (relaxed) | %s\nso ranked GSEA instead: all %s genes tested, ranked by the DESeq2 statistic\nbar and number = leading-edge genes of the term | %s",
                         why, fmt(n_rk),
                         if (n_sig > 0) sprintf("%d of %d terms with padj < %s shown", min(n_sig, enr_n_show), n_sig, enr_term_padj) else
                           sprintf("NO term with padj < %s: the %d smallest p-values shown, not significant", enr_term_padj, min(nrow(gx), enr_n_show))),
                 file.path(vd, paste0("enrichment_", dr, ".tiff")), xl = "number of leading-edge genes in the GO term")
    }
    summ[[dr]] <- data.table(direction = dr, side = side, method = method, n_genes_passing = n_pass, n_genes_tested = nrow(top), n_genes_in_GO = n_go, n_background = length(universe),
                             n_terms_tested = n_terms, n_terms_significant = n_sig, plot = has_plot, note = note)
    message(sprintf("    %-4s %-12s %3d genes in the top-100 list | %d GO term(s) with padj < %s", dr, method, nrow(top), n_sig, enr_term_padj))
  }
  fwrite(rbindlist(summ), file.path(vd, "enrichment_summary.csv"))
}

## ---- de-export
## every DE result as Excel files, in clear subfolders; the CSV files of STEPS 4-7 stay where they are
for (d in c(export_dir, file.path(export_dir, c("1_Same_cell_state", "2_Same_celltype", "3_Within_condition")))) dir.create(d, recursive = TRUE, showWarnings = FALSE)
hs_e  <- openxlsx::createStyle(textDecoration = "bold", fgFill = "#DDEBF7", border = "bottom")
ttl_e <- openxlsx::createStyle(textDecoration = "bold", fontSize = 13)
nte_e <- openxlsx::createStyle(fontColour = "#404040", textDecoration = "italic")
## a sheet: row 1 = what it is (comparison, analysis, content), row 2 = how to read it, the table from row 4
put_sheet <- function(wb, nm, title, note, x) {
  openxlsx::addWorksheet(wb, nm)
  openxlsx::writeData(wb, nm, title, startRow = 1, startCol = 1); openxlsx::addStyle(wb, nm, ttl_e, rows = 1, cols = 1)
  openxlsx::writeData(wb, nm, note, startRow = 2, startCol = 1);  openxlsx::addStyle(wb, nm, nte_e, rows = 2, cols = 1)
  if (!nrow(x)) { openxlsx::writeData(wb, nm, "no genes", startRow = 4, startCol = 1); return(invisible()) }
  openxlsx::writeData(wb, nm, x, startRow = 4, headerStyle = hs_e); openxlsx::freezePane(wb, nm, firstActiveRow = 5, firstActiveCol = 2)
  openxlsx::setColWidths(wb, nm, cols = 1, widths = max(12, min(45, max(nchar(as.character(x[[1]])), na.rm = TRUE) + 2)))
}
kv <- function(...) { z <- list(...); data.table(item = names(z), value = vapply(z, function(v) paste(v, collapse = ", "), "")) }
col_dict <- function(tst, rf) data.table(column = c("gene", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj",
    "padj_smiDE_relaxed / padj_no_smiDE / padj_smiDE_strict", "lncRNA_of_interest", paste0("mean_norm_", tst, " / mean_norm_", rf), paste0("pct_cells_", tst, " / pct_cells_", rf),
    "overlap_ratio_<condition>", "smiDE_relaxed", "smiDE_strict", "same_change_in_clusters", "log2FC_shrunk_apeglm", "tier", "what_smiDE_changes", "rank_by_padj",
    "ID / Description", "GeneRatio", "BgRatio", "p.adjust", "geneID", "Count", "setSize", "enrichmentScore", "NES", "core_enrichment"),
  meaning = c("gene name", "mean normalised count over the patients (DESeq2)", paste0("log2 fold change = ", tst, " / ", rf, ": positive = higher in ", tst, ", negative = higher in ", rf),
    "standard error of log2FoldChange", "Wald statistic", "p-value (DESeq2 Wald test)", "Benjamini-Hochberg adjusted p-value over the genes of that version",
    "padj in each version; empty = the gene is not in that version (removed by smiDE)", "TRUE = one of the lncRNAs of interest",
    "mean normalised pseudobulk count per patient", "% of cells with >= 1 count", "smiDE overlap ratio of the cell type in that condition (>= 1 = at risk of neighbour signal)",
    "TRUE = kept by smiDE applied (relaxed)", "TRUE = kept by smiDE applied (strict, rule of Script5)", "PART 2: clusters in which the gene changes in the same direction with p < 0.05",
    "log2FC shrunk with apeglm (for ranking only)", "significant (padj < 0.05), suggestive (0.05 <= padj < 0.10), or p < 0.05 only / smallest p-values when nothing passed",
    "how smiDE changes the result of the gene", "rank of the gene in the top-100 list",
    "GO term", "genes of the list in the term / genes of the list in GO", "genes of the background in the term / genes of the background in GO",
    "Benjamini-Hochberg adjusted p-value of the term", "the genes of the list in the term", "number of genes of the list in the term (the bar of the plot); in the GSEA sheets: number of leading-edge genes",
    "GSEA: genes of the term among the genes tested", "GSEA: enrichment score", "GSEA: normalised enrichment score (> 0 = at the top of the ranking, higher in the first condition; < 0 = lower)",
    "GSEA: the leading-edge genes, which drive the enrichment"))

all_files <- list()
grp_short <- function(a) if (a$part == "1_Same_cell_state" && nzchar(a$cluster)) paste(a$cluster, a$code) else sub("^All ", "", a$group)
mains <- unique(index_e[part != "3_Within_condition", .(part, comparison, group, cluster, code, members_test, members_ref, test, ref, dir)])
for (i in seq_len(nrow(mains))) {
  a <- mains[i]; r <- index_e[part == a$part & comparison == a$comparison & group == a$group]; d <- file.path(out_dir, a$dir)
  tst <- a$test; rf <- a$ref; cl <- cmp_lab(a$comparison)
  ana_name <- if (a$part == "2_Same_celltype" && !startsWith(a$group, "All ")) paste0("All ", a$group) else a$group
  head_ <- paste0(cl, " | ", ana_name)
  sub_dir <- file.path(export_dir, a$part, a$comparison); dir.create(sub_dir, recursive = TRUE, showWarnings = FALSE)
  f_out <- file.path(sub_dir, paste0(safe_name(ana_name), "__", a$comparison, ".xlsx"))
  message("  Excel | ", head_)
  wb <- openxlsx::createWorkbook()
  done <- r[status == "done"]
  sheets <- data.table(sheet = character(), holds = character())
  add <- function(nm, holds) sheets <<- rbind(sheets, data.table(sheet = nm, holds = holds))
  ab <- kv(comparison = cl, analysis = ana_name, part = part_lab[[a$part]], cluster = a$cluster, `cell state code` = a$code,
           `clusters compared, test` = a$members_test, `clusters compared, ref` = a$members_ref,
           `log2 fold change` = paste0(tst, " / ", rf, " (positive = higher in ", tst, ", negative = higher in ", rf, ")"),
           `patients (test / ref)` = paste0(r$n_patients_test[1], " ", tst, " / ", r$n_patients_ref[1], " ", rf),
           `cells (test / ref)` = paste0(fmt(r$n_cells_test[1]), " / ", fmt(r$n_cells_ref[1])),
           `panel genes / passed the low-expression filter` = paste0(fmt(r$n_genes_panel[1]), " / ", if (is.na(r$n_expressed[1])) "" else fmt(r$n_expressed[1])),
           `DESeq2 fit` = r$fit[1], status = if (nrow(done)) "done" else r$status[1],
           `significant / suggestive` = paste0("padj < ", padj_cut, " / ", padj_cut, " <= padj < ", padj_suggestive),
           `CSV files of this analysis` = d)
  ab <- ab[nzchar(value) & value != "NA"]
  put_sheet(wb, "About", head_, "What this workbook holds; the sheet 'Sheets' lists every sheet, the sheet 'Columns' explains the columns.", ab)
  smr <- r[, .(version = filters[filter], genes_tested = n_genes_tested, significant = n_significant, significant_higher = n_up, significant_lower = n_down,
               significant_flagged_by_smiDE = n_sig_flagged, suggestive = n_suggestive, suggestive_higher = n_sugg_up, suggestive_lower = n_sugg_down,
               p_below_0.05 = n_nominal, pct_p_below_0.05 = pct_nominal, genes_higher = genes_up, genes_lower = genes_down, status)]
  setnames(smr, c("significant_higher", "significant_lower", "suggestive_higher", "suggestive_lower"),
           paste0(c("significant_higher_in_", "significant_lower_in_", "suggestive_higher_in_", "suggestive_lower_in_"), tst))
  put_sheet(wb, "Summary", paste0(head_, " | number of genes per version"), "As in the summary table of the page.", smr); add("Summary", "number of genes per version, as on the page")
  vsh <- c(smiDE_relaxed = "smiDE", no_smiDE = "noSmiDE", smiDE_strict = "strict")
  for (v in names(filters)) {
    vv <- file.path(d, v)
    put_sheet(wb, paste0("Significant_", vsh[[v]]), paste0(head_, " | significant genes (padj < ", padj_cut, ") | ", filters[[v]]),
              paste0("log2FC = ", tst, " / ", rf, ". Sorted by padj."), rd(file.path(vv, "significant.csv")))
    add(paste0("Significant_", vsh[[v]]), paste0("significant genes, ", filters[[v]]))
    put_sheet(wb, paste0("Suggestive_", vsh[[v]]), paste0(head_, " | suggestive genes (", padj_cut, " <= padj < ", padj_suggestive, ") | ", filters[[v]]),
              paste0("log2FC = ", tst, " / ", rf, ". Sorted by padj."), rd(file.path(vv, "suggestive.csv")))
    add(paste0("Suggestive_", vsh[[v]]), paste0("suggestive genes, ", filters[[v]]))
    if (v != "smiDE_strict") {
      put_sheet(wb, paste0("Table_shown_", vsh[[v]]), paste0(head_, " | the table shown on the page | ", filters[[v]]),
                "Significant and suggestive genes; if there are none, the genes with p < 0.05 (or the smallest p-values).", rd(file.path(vv, "table_shown.csv")))
      add(paste0("Table_shown_", vsh[[v]]), paste0("the table shown on the page, ", filters[[v]]))
    }
  }
  ag <- rd(file.path(d, "all_genes.csv"))
  put_sheet(wb, "All_genes", paste0(head_, " | every gene tested, all three versions"), paste0("log2FC = ", tst, " / ", rf, ". An empty padj = the gene is not in that version (removed by smiDE)."), ag)
  add("All_genes", "every gene tested, with the padj of the three versions")
  put_sheet(wb, "smiDE_vs_without", paste0(head_, " | what smiDE changes, gene by gene"), "Every gene with padj < 0.10 in either version.", rd(file.path(d, "comparison_smiDE_vs_without.csv")))
  add("smiDE_vs_without", "what smiDE changes, gene by gene (table of the page)")
  put_sheet(wb, "lncRNAs_of_interest", paste0(head_, " | the lncRNAs of interest"), paste0("log2FC = ", tst, " / ", rf, "."), rd(file.path(d, "lncRNAs_of_interest.csv")))
  add("lncRNAs_of_interest", "the lncRNAs of interest (table of the page)")
  put_sheet(wb, "Samples", paste0(head_, " | the cells each patient contributed"), "included = FALSE: fewer cells than the minimum, left out.", rd(file.path(d, "samples.csv")))
  add("Samples", "the cells and counts of each patient (table of the page)")
  for (dr in c("up", "down")) {
    side <- if (dr == "up") paste0("higher in ", tst) else paste0("lower in ", tst, " (higher in ", rf, ")")
    put_sheet(wb, paste0("Top100_", dr, "_smiDE"), paste0(head_, " | top 100 genes ", side, " | smiDE applied (relaxed)"),
              paste0("padj < ", enr_padj, " and log2FC ", if (dr == "up") ">= " else "<= ", if (dr == "up") enr_lfc else -enr_lfc, ", ranked by padj: the genes of the enrichment."),
              rd(file.path(d, "smiDE_relaxed", paste0("top100_", dr, ".csv"))))
    add(paste0("Top100_", dr, "_smiDE"), paste0("the top 100 genes ", side, " used for the enrichment"))
    put_sheet(wb, paste0("GO_BP_", dr, "_smiDE"), paste0(head_, " | GO biological processes of the genes ", side, " | smiDE applied (relaxed)"),
              paste0("Over-representation test (clusterProfiler enrichGO), background = genes tested; every term tested, sorted by padj (p.adjust). Plot: terms with p.adjust < ", enr_term_padj, "."),
              rd(file.path(d, "smiDE_relaxed", paste0("enrichment_GO_BP_", dr, ".csv"))))
    add(paste0("GO_BP_", dr, "_smiDE"), paste0("enrichment of GO biological processes, genes ", side))
    gf <- file.path(d, "smiDE_relaxed", paste0("gsea_GO_BP_", dr, ".csv"))
    if (file.exists(gf)) {
      put_sheet(wb, paste0("GSEA_GO_BP_", dr, "_smiDE"), paste0(head_, " | ranked GSEA, GO biological processes enriched in the genes ", side, " | smiDE applied (relaxed)"),
                paste0("Used because the top-100 list gave no enrichment (fewer than ", enr_min_genes, " genes, or no GO term with padj < ", enr_term_padj, "): all genes tested, ranked by the DESeq2 statistic (clusterProfiler gseGO); ",
                       if (dr == "up") "NES > 0" else "NES < 0", ". Count = leading-edge genes (core_enrichment). Sorted by padj (p.adjust)."), rd(gf))
      add(paste0("GSEA_GO_BP_", dr, "_smiDE"), paste0("ranked GSEA (used instead of the empty top-100 list), genes ", side))
    }
  }
  put_sheet(wb, "Sheets", paste0(head_, " | the sheets of this workbook"), "", sheets)
  put_sheet(wb, "Columns", paste0(head_, " | what the columns mean"), "", col_dict(tst, rf))
  openxlsx::worksheetOrder(wb) <- c(1, length(openxlsx::sheets(wb)) - 1, length(openxlsx::sheets(wb)), 2:(length(openxlsx::sheets(wb)) - 2))
  openxlsx::saveWorkbook(wb, f_out, overwrite = TRUE)
  all_files[[length(all_files) + 1]] <- data.table(part = part_lab[[a$part]], comparison = cl, analysis = ana_name, status = if (nrow(done)) "done" else r$status[1],
    significant_smiDE_relaxed = r[filter == "smiDE_relaxed", n_significant][1], significant_without_smiDE = r[filter == "no_smiDE", n_significant][1],
    file = substring(f_out, nchar(export_dir) + 2L))
}

## per comparison and part: the significant and suggestive genes of every analysis, one sheet each
for (pp in c("1_Same_cell_state", "2_Same_celltype")) for (cmp in unique(mains[part == pp, comparison])) {
  m <- mains[part == pp & comparison == cmp]; if (!nrow(m)) next
  if (pp == "1_Same_cell_state") m <- m[order(cluster)]
  cl <- cmp_lab(cmp); wb <- openxlsx::createWorkbook(); used <- c("Index"); ix <- list()
  for (i in seq_len(nrow(m))) {
    a <- m[i]; d <- file.path(out_dir, a$dir)
    ana_name <- if (pp == "2_Same_celltype" && !startsWith(a$group, "All ")) paste0("All ", a$group) else a$group
    x <- rbindlist(lapply(names(filters)[1:2], function(v) rbindlist(list(
           if (nrow(z <- rd(file.path(d, v, "significant.csv")))) cbind(version = filters[[v]], tier = "significant", z),
           if (nrow(z <- rd(file.path(d, v, "suggestive.csv"))))  cbind(version = filters[[v]], tier = "suggestive", z)), fill = TRUE)), fill = TRUE)
    nm <- substr(safe_name(grp_short(a)), 1, 31); nm <- make.unique(c(used, nm), sep = "_")[length(used) + 1]; nm <- substr(nm, 1, 31); used <- c(used, nm)
    put_sheet(wb, nm, paste0(cl, " | ", ana_name, " | significant and suggestive genes, smiDE applied (relaxed) and without smiDE"),
              paste0("log2FC = ", m$test[1], " / ", m$ref[1], ". The full results of this analysis are in ", safe_name(ana_name), "__", cmp, ".xlsx."), x)
    r <- index_e[part == pp & comparison == cmp & group == a$group]
    ix[[i]] <- data.table(sheet = nm, analysis = ana_name, status = r$status[1],
                          significant_smiDE_relaxed = r[filter == "smiDE_relaxed", n_significant][1], suggestive_smiDE_relaxed = r[filter == "smiDE_relaxed", n_suggestive][1],
                          significant_without_smiDE = r[filter == "no_smiDE", n_significant][1], suggestive_without_smiDE = r[filter == "no_smiDE", n_suggestive][1])
  }
  put_sheet(wb, "Index", paste0(cl, " | ", part_lab[[pp]], " | every analysis of this comparison"), "One sheet per analysis; the sheet names are short, the full names are here.", rbindlist(ix))
  openxlsx::worksheetOrder(wb) <- c(length(openxlsx::sheets(wb)), seq_len(length(openxlsx::sheets(wb)) - 1))
  f_out <- file.path(export_dir, pp, cmp, paste0("00_ALL_", if (pp == "1_Same_cell_state") "cell_states" else "cell_types", "__", cmp, ".xlsx"))
  openxlsx::saveWorkbook(wb, f_out, overwrite = TRUE)
  all_files[[length(all_files) + 1]] <- data.table(part = part_lab[[pp]], comparison = cl, analysis = "every analysis: significant and suggestive genes", status = "",
                                                   significant_smiDE_relaxed = NA_integer_, significant_without_smiDE = NA_integer_, file = substring(f_out, nchar(export_dir) + 2L))
}

## PART 3: one workbook per condition
r3_all <- index_e[part == "3_Within_condition"]
for (k in unique(r3_all$cohort)) {
  r3 <- r3_all[cohort == k]; dir.create(file.path(export_dir, "3_Within_condition", k), recursive = TRUE, showWarnings = FALSE)
  wb <- openxlsx::createWorkbook()
  put_sheet(wb, "Splits", paste0(k, " | PART 3: the random splits of the ", k, " patients"), "Group 1 vs Group 2, same relaxed settings; no real difference is expected.",
            unique(r3[, .(combination, group_1, group_2)]))
  put_sheet(wb, "Summary", paste0(k, " | PART 3: every split, cell state and cell type"), "Significant genes should be about 0 and p < 0.05 about 5% or less.",
            r3[, .(combination, group_1, group_2, analysis = group, version = filters[filter], genes_tested = n_genes_tested, significant = n_significant, suggestive = n_suggestive,
                   p_below_0.05 = n_nominal, pct_p_below_0.05 = pct_nominal, genes_higher_in_group_1 = genes_up, genes_lower_in_group_1 = genes_down, status, csv_folder = dir)])
  g3 <- rbindlist(lapply(seq_len(nrow(r3)), function(i) { z <- r3[i]; if (z$status != "done") return(NULL)
    rbindlist(list(if (nrow(s <- rd(file.path(out_dir, z$dir, z$filter, "significant.csv")))) cbind(combination = z$combination, analysis = z$group, version = filters[[z$filter]], tier = "significant", s),
                   if (nrow(s <- rd(file.path(out_dir, z$dir, z$filter, "suggestive.csv"))))  cbind(combination = z$combination, analysis = z$group, version = filters[[z$filter]], tier = "suggestive", s)), fill = TRUE) }), fill = TRUE)
  put_sheet(wb, "Significant_suggestive", paste0(k, " | PART 3: the significant and suggestive genes of every split"), "log2FC = Group 1 / Group 2. Every gene of a split is in all_genes.csv of its CSV folder.", g3)
  f_out <- file.path(export_dir, "3_Within_condition", k, paste0("Part3_", k, "_random_splits.xlsx"))
  openxlsx::saveWorkbook(wb, f_out, overwrite = TRUE)
  all_files[[length(all_files) + 1]] <- data.table(part = part_lab[["3_Within_condition"]], comparison = paste(k, "Group 1 vs Group 2"), analysis = "every split", status = "",
                                                   significant_smiDE_relaxed = NA_integer_, significant_without_smiDE = NA_integer_, file = substring(f_out, nchar(export_dir) + 2L))
}

## the summary workbook
wb <- openxlsx::createWorkbook()
put_sheet(wb, "Files", paste0(run_name, " | differential expression, relaxed settings: every Excel file"), paste0("Folder: ", export_dir), rbindlist(all_files, fill = TRUE))
put_sheet(wb, "All_analyses", paste0(run_name, " | every analysis and version (de_index.csv)"), "One row per analysis and version.",
          index_e[, c(list(part_name = part_lab[part], comparison_name = cmp_lab(comparison)), .SD)])
if (file.exists(file.path(out_dir, "parameters.csv"))) put_sheet(wb, "Settings", paste0(run_name, " | the settings of the run"), "As written to parameters.csv.", rd(file.path(out_dir, "parameters.csv")))
put_sheet(wb, "Enrichment_settings", paste0(run_name, " | the settings of the gene set enrichment"), "",
          kv(results = "smiDE applied (relaxed) only", `genes up` = paste0("padj < ", enr_padj, " and log2FC >= ", enr_lfc, ", ranked by padj, top ", enr_top),
             `genes down` = paste0("padj < ", enr_padj, " and log2FC <= ", -enr_lfc, ", ranked by padj, top ", enr_top),
             `gene sets` = paste0("GO ", enr_ont, " (org.Hs.eg.db ", as.character(utils::packageVersion("org.Hs.eg.db")), "), terms with ", enr_gs_size[1], " to ", enr_gs_size[2], " genes of the background"),
             test = paste0("over-representation, clusterProfiler::enrichGO (clusterProfiler ", as.character(utils::packageVersion("clusterProfiler")), "), Benjamini-Hochberg"),
             background = "every gene tested in that comparison with smiDE applied (relaxed)", `smallest list tested` = enr_min_genes,
             `terms in the plot` = paste0("p.adjust < ", enr_term_padj, ", at most ", enr_n_show, "; if none, the ", enr_n_show, " smallest p-values, marked not significant"),
             `when the top-100 list gives no enrichment (fewer than 5 genes, or no GO term with padj < 0.05)` = paste0("ranked GSEA instead (clusterProfiler::gseGO, GO ", enr_ont, "): all genes tested ranked by the DESeq2 statistic, up = NES > 0, down = NES < 0; seed ", gsea_seed, "; at least ", gsea_min_genes, " genes tested")))
openxlsx::saveWorkbook(wb, file.path(export_dir, "00_Summary_all_analyses.xlsx"), overwrite = TRUE)
message("STEP 7 done. Enrichment in each <analysis>/smiDE_relaxed/ folder of ", out_dir, "\nExcel files in ", export_dir)
