## =============================================================================
## TAA_set2_no_sec01_Script4_Unsupervised_InSituType_Dec27.R - unsupervised InSituType clustering of TAA set 2 without S1_sec01, then the cell typing
## =============================================================================
## All R code of the workbook page "Unsupervised InSituType clustering: TAA set 2 without S1_sec01" (TAA_set2_no_sec01_04_unsupervised_insitutype_Dec27.qmd).
## Made from the TAA version (TAA_Script4_Unsupervised_InSituType_Dec23.R): the same code, for the TAA slide of set 2
## WITHOUT the high-transcript tissue section S1_sec01, i.e. 5 tissue sections: S1_sec02, S1_sec03, S1_sec04, S1_sec05, S1_sec06.
##   - runs the clustering (the Python script) on the QC-filtered cells of these 5 sections (QC03_04_05_06_07_08_09_200counts:
##     QC 03 < 200 transcripts, QC 08 log2(SBR) < 0), unless it is already finished (the finished run, N14, is only read);
##   - reads the run: chosen number of clusters, clusters, maps, marker genes, the 17 marker lists and the dot plots;
##   - makes the R tables and heatmaps of 09_R_simplified_heatmaps_and_tables/ (300 dpi);
##   - then the CELL TYPING, done as for the TAA run:
##     - the markers expressed in each cluster: smooth muscle, endothelial and fibroblast markers read on this run's dot
##       plots with the eye of the TAA selection (ct_hand), the other 14 lists read by the same rule, calibrated on that selection;
##     - the markers of each cluster arranged by dot size, then by redness;
##     - the name of each cluster (ct_spec) from the list with the most, largest and reddest specific markers;
##     - the unique genes of each cluster (FindAllMarkers, ranked by pct.1; top N chosen to keep the lncRNA probes together);
##     - tables, workbook, maps, heatmaps and dot plots labelled by cell type and by cell subtype (300 dpi).
## Tissue: human thoracic aortic aneurysm, TAA slide of set 2, 5 tissue sections (S1_sec02 to S1_sec06; S1_sec01 removed).
## Input:  /Volumes/Untitled 2/Celltyping_Dec/TAA_set2_without_high_transcript/QC03_04_05_06_07_08_09_200counts
## Finished run read: .../QC03_04_05_06_07_08_09_200counts/Results/N14
## Cell-typing results: /Volumes/Untitled 2/Celltyping_Dec/TAA_set2_without_high_transcript/Celltyping_Results (set_dir/Celltyping_Results)
## Methods: Danaher P et al. (2022) Insitutype: likelihood-based cell typing for single cell spatial
##   transcriptomics. bioRxiv doi:10.1101/2022.10.19.512902; https://github.com/Nanostring-Biostats/InSituType
## RUN: step by step (Cmd+Enter), or  source("TAA_set2_no_sec01_Script4_Unsupervised_InSituType_Dec27.R", echo = TRUE)
## =============================================================================

## ---- setup
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })

## ---- input, results folder and scripts
study      <- "TAA_set2_without_sec01"                                          # name of this run on the page and in file names
py_label   <- "TAA"                                                             # label given to the Python script (--input <label>=<object>)
qc_tag     <- "QC03_04_05_06_07_08_09_200counts"                                # QC combination (Quality control page)
set_dir    <- "/Volumes/Untitled 2/Celltyping_Dec/TAA_set2_without_high_transcript"     # <- change here: results folder of this run
if (!dir.exists(dirname(set_dir))) {                          # the disk mounted under its other name
  alt <- Sys.glob(file.path("/Volumes/Untitled 2*", "Celltyping_Dec"))
  if (length(alt)) set_dir <- file.path(alt[1], basename(set_dir))
}
message("results of this run: ", set_dir)
qc_dir     <- file.path(set_dir, qc_tag)                                        # written by the Quality control page
in_file    <- file.path(qc_dir, paste0("seurat_QC_filtered_removed_", qc_tag, ".RDS"))     # INPUT: QC-filtered cells
res_dir    <- file.path(qc_dir, "Results")                                      # results folder (replaced at every new run; earlier results go to _archive_<date>)
py_dir     <- "/Users/maryamuhabilausman/Desktop/Cosmx_analysis/Unsupervised_clustering_latest/terminal/Dec14_2026"   # <- change here: folder of the clustering script
py_file    <- file.path(py_dir, "unsupervised_insitutype_TAA_200counts_allgenes.py")   # the clustering script (Python), the same as for the 6-section TAA run
n_candidates      <- c(14, 15, 16, 17, 18, 20, 22, 24)   # candidate numbers of clusters (the run chooses among them)
## tissue sections the input object must hold: the number found by the Loading page (section_summary.csv); 0 = no check
sec_file          <- file.path(set_dir, "Loading_TAA_set2_without_sec01", "section_summary.csv")
expected_sections <- if (file.exists(sec_file)) nrow(fread(sec_file)) else 0
## a finished run named here is only read: the clustering is NOT started and nothing in its folder is moved; its folder
## (the folder holding N<n>) is used as the results folder. "" = the run made by this script in res_dir (as now).
n_dir_use  <- file.path(qc_dir, "Results", "N14")                                # <- the finished run (N14): read only, InSituType is not started again
if (!dir.exists(n_dir_use)) n_dir_use <- ""                                      # no finished run: the clustering is run by this script
if (nzchar(n_dir_use)) res_dir <- dirname(n_dir_use)
caps_shown <- c(12, 18)                                # dot-plot caps (%) shown on this page
dpi        <- 300
fmt        <- function(n) format(n, big.mark = ",", scientific = FALSE, trim = TRUE)
safe_name  <- function(x) gsub("[^A-Za-z0-9]+", "_", x)       # as in the Python script

## =============================================================================
## RUN THE CLUSTERING (this script only; the workbook page reads the results)
## =============================================================================
## The results folder is REPLACED when it was made from another input object, another clustering script or other
## candidate numbers: everything in it is moved to res_dir/_archive_<date>/ (nothing is deleted), then the clustering
## is run again. A finished run made from the same input, script and settings is not run again (force_rerun <- TRUE
## runs it again anyway); an interrupted run is resumed.
force_rerun <- FALSE    # <- TRUE: replace the results and run the clustering again, even if it is finished
python_bin  <- ""       # <- leave "" to search; or give the Python that has the packages, e.g. "/opt/anaconda3/bin/python3"

if (!nzchar(n_dir_use)) {                    # a finished run is named (n_dir_use): no clustering is started, nothing is moved
stopifnot("input object not found - run the Quality control page (QC-filtered object) first" = file.exists(in_file),
          "clustering script not found - check py_dir / py_file" = file.exists(py_file))
message("input:   ", in_file)
message("script:  ", py_file)
message("results: ", res_dir)

## a Python that can run the clustering script
py_ok <- function(p) {
  if (!nzchar(p) || !file.exists(p)) return(FALSE)
  r <- suppressWarnings(system2(p, c("-c", shQuote("import numpy, scipy, pandas, sklearn, matplotlib, umap")),
                                stdout = FALSE, stderr = FALSE))
  identical(as.integer(r), 0L)
}
if (!nzchar(python_bin)) {
  home <- path.expand("~")
  cand <- c(Sys.getenv("PYTHON_BIN"), unname(Sys.which(c("python3", "python"))),
            file.path(home, c("miniconda3", "anaconda3", "miniforge3", "mambaforge", "opt/anaconda3"), "bin", "python3"),
            file.path(c("/opt/anaconda3", "/opt/miniconda3", "/opt/homebrew", "/usr/local", "/opt/homebrew/Caskroom/miniforge/base"), "bin", "python3"),
            file.path(dirname(py_file), c(".venv", "venv"), "bin", "python3"))
  cand <- unique(cand[nzchar(cand)])
  hit <- Filter(py_ok, cand)
  if (!length(hit)) stop("no Python with numpy, scipy, pandas, scikit-learn, matplotlib and umap-learn was found.\n",
                         "Set python_bin above to the Python you use for the clustering (in the Terminal: which python3).")
  python_bin <- hit[[1]]
} else stopifnot("python_bin cannot run the clustering (missing packages?)" = py_ok(python_bin))
message("python:  ", python_bin)

## what the results are made from: the input object (path, size, date), the clustering script and its settings
stamp_file <- file.path(res_dir, "RUN_INPUT.txt")
done_file  <- file.path(res_dir, "RUN_COMPLETE.txt")
in_info    <- file.info(in_file)
stamp_now  <- c(normalizePath(in_file), format(in_info$size, scientific = FALSE), format(in_info$mtime, "%Y-%m-%d %H:%M:%S"),
                paste0("script: ", normalizePath(py_file), " | md5 ", unname(tools::md5sum(py_file))),
                paste0("n_candidates: ", paste(n_candidates, collapse = ",")),
                paste0("expected_sections: ", expected_sections))
same_input <- file.exists(stamp_file) && identical(readLines(stamp_file), stamp_now)
if (same_input && file.exists(done_file) && !force_rerun) {
  message("the clustering of this input object is already finished (", readLines(done_file)[1], ") - not run again")
} else {
  ## 1. the input is checked BEFORE anything is replaced: it must hold the expected number of tissue sections
  if (expected_sections > 0) {
    suppressPackageStartupMessages(library(SeuratObject))
    message("checking the tissue sections of the input object (reading it once) ...")
    md0 <- readRDS(in_file)[[]]
    stopifnot("the input object has no section_id column" = "section_id" %in% names(md0))
    sec0 <- table(section_id = as.character(md0$section_id)); rm(md0); invisible(gc())
    print(sec0)
    if (length(sec0) != expected_sections)
      stop("the input object holds ", length(sec0), " tissue sections, ", expected_sections, " were expected:\n  ", in_file,
           "\nThis is not the object to cluster (check paths: qc_counts_dir in the config). Nothing was replaced.")
    message("input object: ", length(sec0), " tissue sections, as expected")
  }
  ## 2. results of another input, script or setting (or force_rerun): moved to _archive_<date>, nothing deleted
  if (dir.exists(res_dir) && (force_rerun || !same_input)) {
    old <- setdiff(list.files(res_dir), grep("^_archive_", list.files(res_dir), value = TRUE))
    if (length(old)) {
      arch <- file.path(res_dir, paste0("_archive_", format(Sys.time(), "%Y%m%d_%H%M%S"))); dir.create(arch)
      for (f in old) stopifnot(file.rename(file.path(res_dir, f), file.path(arch, f)))
      message(if (force_rerun) "force_rerun = TRUE" else "the results folder was not made from this input, script and settings",
              ": its earlier contents were moved to ", arch, " (nothing deleted)")
    }
  }
  ## 3. the clustering
  dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(stamp_now, stamp_file)
  unlink(done_file)
  log_file <- file.path(res_dir, "run_log.txt")
  args <- c(shQuote(py_file), "--input", shQuote(paste0(py_label, "=", normalizePath(in_file))),
            "--output", shQuote(res_dir), "--rscript", shQuote(file.path(R.home("bin"), "Rscript")),
            "--n-candidates", paste(n_candidates, collapse = ","), "--expected-sections", expected_sections)
  keep_awake <- if (nzchar(Sys.which("caffeinate"))) "caffeinate -i" else ""    # macOS: the computer does not sleep during the run
  message("starting the clustering (this takes hours; messages also go to ", log_file, ") ...")
  cmd <- paste(keep_awake, shQuote(python_bin), "-u", paste(args, collapse = " "), "2>&1 | tee -a", shQuote(log_file),
               "; exit ${PIPESTATUS[0]}")
  status <- system2("bash", c("-c", shQuote(cmd)))
  if (!identical(as.integer(status), 0L) || !file.exists(file.path(res_dir, "00_choose_n_evidence", "chosen_n_report.txt")))
    stop("the clustering stopped with an error - see the messages above or ", log_file,
         ". Start this script again to resume.")
  writeLines(c(format(Sys.time(), "%Y-%m-%d %H:%M"), in_file), done_file)
  message("clustering finished")
}
## the tissue sections the run found (sections_per_object.csv, written by the run before clustering)
if (file.exists(file.path(res_dir, "sections_per_object.csv"))) print(fread(file.path(res_dir, "sections_per_object.csv")))
} else message("reading the finished run ", n_dir_use, " (the clustering is not run again)")

## ---- results
ev_dir <- file.path(res_dir, "00_choose_n_evidence")
if (nzchar(n_dir_use)) {                                       # the finished run given at the top
  stopifnot("n_dir_use not found" = dir.exists(n_dir_use))
  n_dir  <- n_dir_use
  n_used <- as.integer(sub("^N", "", basename(n_dir)))
} else {
  stopifnot("no finished clustering in res_dir - run the R script TAA_set2_no_sec01_Script4_Unsupervised_InSituType_Dec27.R first" =
              file.exists(file.path(res_dir, "RUN_COMPLETE.txt")))
  chosen <- readLines(file.path(ev_dir, "chosen_n_report.txt"))
  n_used <- as.integer(sub("^chosen n = ", "", chosen[1]))     # number of clusters chosen by the run
  n_dir  <- file.path(res_dir, paste0("N", n_used))
}
stopifnot("no N<n> folder for the chosen number of clusters" = dir.exists(n_dir))
params <- fread(file.path(n_dir, "parameters.csv"))
par_v  <- function(p) params[parameter == p, value]
r_out  <- file.path(n_dir, "09_R_simplified_heatmaps_and_tables")   # written by this page
dir.create(r_out, recursive = TRUE, showWarnings = FALSE)

## the number of clusters: how the run chose it, told from evidence_per_n.csv
ev_file <- file.path(ev_dir, "evidence_per_n.csv")
ev <- if (file.exists(ev_file)) fread(ev_file) else NULL
n_story <- function(short = FALSE) {
  cand <- par_v("n_candidates"); genes <- fmt(as.integer(par_v("n_genes")))
  if (is.null(ev) || !n_used %in% ev$n)
    return(sprintf("The number of clusters was set by hand to **%d** (`--n-override`), so no candidate range was compared.", n_used))
  shortfall <- function(r) {                     # which of the three checks a candidate did not meet, in words
    x <- character(0)
    if (!is.na(r$z_vs_prev) && r$z_vs_prev < 2)
      x <- c(x, sprintf("adding clusters no longer explained the held-out cells clearly better (gain z = %.2f, where 2 marks a clear gain)", r$z_vs_prev))
    if (!is.na(r$ARI_between_seeds) && r$ARI_between_seeds < 0.6)
      x <- c(x, sprintf("the two random seeds agreed only partly on how the cells should be grouped (adjusted Rand index %.2f, where 0.6 marks a reproducible grouping)", r$ARI_between_seeds))
    if (r$min_distinct_genes < 3)
      x <- c(x, sprintf("at least one cluster had fewer than 3 genes of its own (the weakest had %d)", r$min_distinct_genes))
    paste(x, collapse = ", and ")
  }
  i <- match(n_used, ev$n); ok <- as.logical(ev$pass_all)
  cand_txt <- gsub(",", ", ", cand)
  intro <- sprintf(paste0("A range of candidate numbers (%s) was tested, because the number of cell populations in the %s tissue is not ",
                          "known in advance: the smallest numbers separate only the main cell classes of the aortic wall, the larger ones ",
                          "also split those classes into states. "), cand_txt, study)
  if (all(ok)) {
    why <- sprintf(paste0("Every candidate met all three checks, so **%d clusters**, the largest number in the range, was the best fit ",
                          "with all %s panel genes: each step up explained new cells better, was reproduced by a second random seed ",
                          "and gave every cluster genes of its own."), n_used, genes)
  } else if (ok[i]) {
    why <- sprintf(paste0("**%d clusters** was the best fit with all %s panel genes: it is the largest number in the range at which ",
                          "the grouping explained new cells better, was reproduced by a second random seed and gave every cluster genes ",
                          "of its own. At %d clusters %s, so dividing the cells further would have added clusters that the data do not define."),
                   n_used, genes, ev$n[i + 1], shortfall(ev[i + 1]))
  } else {                                       # the smallest candidate is kept as the most conservative grouping
    more <- ev[n > n_used]
    larger_ok <- nrow(more) > 0 && any(as.logical(more$pass_all))
    ari_txt <- ""
    if (nrow(more) && any(!is.na(more$ARI_between_seeds))) {
      r <- range(more$ARI_between_seeds, na.rm = TRUE)
      ari_txt <- if (diff(r) < 0.005) sprintf(" (agreement between seeds %.2f)", r[1]) else sprintf(" (agreement between seeds %.2f to %.2f)", r[1], r[2])
    }
    if (!larger_ok) {
      why <- sprintf(paste0("**%d clusters** was the best fit with all %s panel genes. It is the smallest number in the range, and none of ",
                            "the larger numbers gave a grouping that met all three checks%s, so dividing the cells more finely was not ",
                            "supported by the data. Even at %d clusters %s; the run keeps the smallest candidate in this situation ",
                            "because it is the most conservative grouping."),
                     n_used, genes, ari_txt, n_used, shortfall(ev[i]))
    } else {
      why <- sprintf(paste0("**%d clusters** was kept, the smallest number in the range, with all %s panel genes. At %d clusters %s. ",
                            "The run only moves up the range from a grouping that meets all three checks, so it kept %d clusters as the ",
                            "most conservative grouping. Larger numbers that met the checks on their own (%s) can be made for comparison ",
                            "with the option `--extra-n`."),
                     n_used, genes, n_used, shortfall(ev[i]), n_used, paste(more[as.logical(pass_all), n], collapse = ", "))
    }
  }
  if (short) why else paste0(intro, why)
}

## ---- the tables and plots of this script are replaced at every run
unlink(r_out, recursive = TRUE)
dir.create(r_out, recursive = TRUE, showWarnings = FALSE)

## ---- input
params[parameter %in% c("input_rds", "n_cells", "n_genes", "n_genes_clustering", "control_probes_removed", "neg_assay")]

## ---- background
if (file.exists(file.path(res_dir, "background_per_section.csv"))) fread(file.path(res_dir, "background_per_section.csv")) else cat("background_per_section.csv not found in", res_dir, "\n")

## ---- cohorts
params[parameter %in% c("cohort_columns", "n_cohorts")]

## ---- evidence
if (!is.null(ev)) ev[, .(n, heldout_ll_per_cell = round(heldout_ll_per_cell, 2), z_vs_prev = round(z_vs_prev, 2),
       ARI_between_seeds = round(ARI_between_seeds, 2), min_distinct_genes, smallest_cluster_pct_test,
       n_clusters_gt80pct_one_section, pass_all)]

## ---- why this number of clusters (the text shown on the page)
cat(n_story(), "\n")

## ---- cluster-key
key <- fread(file.path(n_dir, "cluster_key_and_counts.csv"))
key[, intersect(c("cluster", "n_cells", "pct_cells", "mean_posterior", "median_transcripts", "top_section",
                  "pct_from_top_section", "n_sections_with_5pct"), names(key)), with = FALSE]

## ---- maps-all-clusters
pal28 <- c("#E6194B", "#3CB44B", "#4363D8", "#F58231", "#911EB4", "#42D4F4", "#F032E6",
           "#9A6324", "#469990", "#BFEF45", "#800000", "#FFE119", "#000075", "#808000",
           "#FF8FB1", "#A9A9A9", "#005300", "#009FFF", "#C77CFF", "#FF6F61", "#00FFBE",
           "#D4A017", "#7F7FFF", "#8B008B", "#2F4F4F", "#E9967A", "#556B2F", "#FF1493")   # the run's palette
lv   <- key$cluster                                                   # clusters in the run's order
cols <- setNames(if (length(lv) <= 28) pal28[seq_along(lv)] else grDevices::colorRampPalette(pal28)(length(lv)), lv)
cc   <- fread(file.path(n_dir, "cells_cluster.csv"), select = c("cell_id", "x_plot", "y_plot", "cluster"))
## one map, every cell coloured by its cluster; names and cell numbers only in the legend
## (the R script redraws it on every run; the page reuses it if it is already newer than the table it is drawn from)
map_all_clusters <- function(d, title, file, src, equal = TRUE) {
  if (file.exists(file) && file.mtime(file) >= max(file.mtime(src))) {
    message(basename(file), ": already made from the same results - not redrawn"); return(invisible(file))
  }
  pt <- if (nrow(d) > 2e5) 0.3 else if (nrow(d) > 5e4) 0.6 else 1.5     # dot size for the number of cells
  set.seed(42); d <- d[sample(.N)]                                    # random drawing order: no cluster hides another
  n_k  <- d[, .N, by = cluster]
  labs <- setNames(sprintf("%s  (n = %s)", n_k$cluster, fmt(n_k$N)), n_k$cluster)[lv]
  p <- ggplot(d, aes(x, y, colour = factor(cluster, levels = lv))) +
    geom_point(size = pt, alpha = 0.7, stroke = 0, shape = 16) +
    scale_colour_manual(values = cols, labels = labs, name = "Cluster", drop = FALSE) +
    guides(colour = guide_legend(override.aes = list(size = 4, alpha = 1))) +
    labs(title = title, x = NULL, y = NULL) + theme_void(base_size = 13) +
    theme(plot.title = element_text(face = "bold"), legend.title = element_text(face = "bold"),
          legend.text = element_text(face = "bold"))
  if (equal) p <- p + coord_equal()
  ggsave(file, p, width = 13, height = 10, dpi = dpi, bg = "white")
  invisible(file)
}
f_tissue <- map_all_clusters(cc[, .(x = x_plot, y = y_plot, cluster)],
                             paste0(study, ": tissue (x-y), all ", length(lv), " clusters"),
                             file.path(r_out, "04_all_clusters_tissue_xy.png"), file.path(n_dir, "cells_cluster.csv"))
ll_file <- list.files(n_dir, "^UMAP_InSituType_logliks_coords.*\\.csv$", full.names = TRUE)[1]
f_llumap <- if (!is.na(ll_file)) {
  ul <- merge(fread(ll_file), cc[, .(cell_id, cluster)], by = "cell_id")
  map_all_clusters(ul[, .(x = UMAP_1, y = UMAP_2, cluster)],
                   paste0(study, ": UMAP of InSituType log-likelihoods, all ", length(lv), " clusters"),
                   file.path(r_out, "05_all_clusters_UMAP_InSituType_logliks.png"), ll_file, equal = FALSE)
} else NA_character_

## ---- marker-counts
fread(file.path(n_dir, "05_findallmarkers", "n_genes_per_cluster.csv"))

## ---- top-unique
uq <- fread(file.path(n_dir, "05_findallmarkers", "unique_genes_per_cluster.csv"))
top_unique <- if (nrow(uq)) uq[rank_unique <= 5, .(top_5_unique_genes = paste(gene, collapse = ", ")), by = cluster] else data.table()
fwrite(top_unique, file.path(r_out, "top_5_unique_genes_per_cluster.csv"))
top_unique

## ---- markers-17
## the 17 cell types and their marker genes (tier 1 first, then tier 2), as compiled from the five datasets above
canonical_markers_17 <- list(
  `Smooth muscle` = c(   # 113 genes: 43 tier 1, then 70 tier 2
    "ITGA8", "SMTN", "DES", "MYOCD", "ACTC1", "KCNMB1", "RAMP1", "MYH10", "SLC22A3", "KALRN", "LMO7",
    "ST6GAL2", "TRAK2", "PCDH7", "TNFRSF11B", "CDH13", "PRUNE2", "MYO1D", "SUSD5", "HSPA2", "SGCD", "FBXO32",
    "FEZ1", "BMPR1B", "SGCB", "SUGCT", "INHBA", "CLIC4", "SHROOM3", "ARHGEF26", "TNFRSF12A", "CD151", "THRB",
    "ITGA11", "EXT1", "ZNF385D", "GFPT1", "GLDN", "MYEF2", "CFL2", "ITGA3", "HACD1", "PFKM", "TAGLN", "ACTA2",
    "MYH11", "MYL9", "SYNPO2", "TPM2", "MYLK", "CNN1", "CARMN", "ACTG2", "LMOD1", "PLN", "CSRP1", "RGS5",
    "SORBS1", "RCAN2", "TPM1", "FLNA", "PDE3A", "ENAH", "DMD", "EDIL3", "ANGPT1", "NTRK3", "MSRB3", "NDUFA4L2",
    "DSTN", "NEXN", "SORT1", "PDLIM3", "FHL1", "ITGB1", "PDGFA", "RYR2", "PRKG1", "C11orf96", "ID4", "GPR176",
    "CSPG4", "PRR16", "AKAP6", "PDE1A", "CAP2", "HEY2", "PPP1R12B", "PDE5A", "CACNA1C", "TEAD3", "FBLIM1",
    "ADIRF", "ITGA1", "CNTN4", "TTLL7", "VCL", "HCFC1R1", "RBPMS", "YAP1", "PLS3", "LDB3", "PDLIM7", "SPEG",
    "SMOC2", "NPNT", "SLC25A4", "CRIP1", "ANO1", "EFHD1", "COL4A1", "MAP3K20", "MORF4L2"
  ),
  `Pericyte` = c(   # 58 genes: 10 tier 1, then 48 tier 2
    "PDE1C", "STEAP4", "FAM162B", "COX4I2", "KCNJ8", "HIGD1B", "RGS6", "CCL8", "CCL19", "REM1", "NOTCH3",
    "MCAM", "ACTA2", "TAGLN", "MYL9", "RGS5", "NDUFA4L2", "CSPG4", "ADGRL3", "SLC7A2", "RBPMS", "EPS8", "FHL5",
    "EDNRA", "ITGA7", "SYNPO2", "RNF152", "ADAMTS4", "NTRK3", "C1QTNF1", "PDE3A", "CLSTN2", "COL4A1",
    "CACNA1C", "ENPEP", "COL4A2", "DGKG", "CACNB2", "NFASC", "NCKAP5", "COL18A1", "CCDC102B", "CTNNA3",
    "ARHGAP42", "CNR1", "SSTR2", "AVPR1A", "LGI4", "LDB3", "ATP1B2", "ANO1", "CDH6", "SUSD2", "CARMN", "ACTG2",
    "ADRA2A", "HRC", "SLC2A4"
  ),
  `Fibroblast` = c(   # 66 genes: 66 tier 1, then 0 tier 2
    "DCN", "FBN1", "TWIST2", "CXCL14", "SCARA5", "LUM", "MFAP5", "APOD", "FBLN1", "MMP2", "PRRX1", "SFRP2",
    "PI16", "PDGFRL", "CFD", "NEGR1", "FGF7", "BOC", "COL6A3", "C1S", "SPON1", "VIT", "ABCA9", "PLA2G2A",
    "ABCA6", "GAS1", "PCOLCE2", "SVEP1", "AOX1", "SLIT2", "ABCA8", "PODN", "DCLK1", "LOX", "PCOLCE", "IGF1",
    "SNED1", "C1orf21", "MFAP2", "SPOCK1", "MXRA8", "CTSK", "F3", "LRP1", "UAP1", "LAMB1", "NOVA1", "NNMT",
    "SRPX2", "GATA6", "SNAI2", "ANK2", "PMP22", "MEDAG", "PLPP3", "STEAP2", "MEIS1", "CTSF", "SLC19A2",
    "HSD11B1", "SERPINE2", "CYGB", "PTPN13", "FOXP2", "OSMR", "PRICKLE2"
  ),
  `Adipocyte` = c(   # 15 genes: 15 tier 1, then 0 tier 2
    "GPAM", "AQP7", "PLIN4", "PNPLA2", "PLIN1", "ADIPOQ", "CIDEA", "CIDEC", "LEP", "LIPE", "TUSC5", "TENM3",
    "ACO1", "SLC19A3", "FASN"
  ),
  `Mesothelial` = c(   # 14 genes: 14 tier 1, then 0 tier 2
    "PRG4", "MUC16", "CALB2", "BNC1", "ITLN1", "LRRN4", "MSLN", "UPK1B", "UPK3B", "WT1", "RBFOX1", "WWC1",
    "CA12", "FRAS1"
  ),
  `Endothelial` = c(   # 70 genes: 70 tier 1, then 0 tier 2
    "VWF", "PECAM1", "EMCN", "CDH5", "FLT1", "MMRN1", "ACKR1", "PLVAP", "CLEC14A", "TIE1", "FLT4", "NOS3",
    "EGFL7", "TEK", "ERG", "CLDN5", "TFF3", "CCL21", "PROX1", "SOX17", "SOX18", "KDR", "HEY1", "GJA5", "LDB2",
    "ADGRL4", "RAMP3", "LIFR", "PALMD", "PODXL", "CALCRL", "DOCK9", "F8", "MTUS1", "HEG1", "SPRY1", "PTPRM",
    "GPM6A", "ITGB4", "PIK3R3", "EPB41L4A", "PLPP1", "NOTCH4", "HSPG2", "RASGRF2", "ZNF521", "ITGA6",
    "RAPGEF5", "ID1", "TNFRSF10D", "CCL14", "SLCO2A1", "CYYR1", "PTPRB", "DIPK2B", "NOSTRIN", "TCF4", "PLAT",
    "RAPGEF4", "IFI27", "RAPGEF3", "TMTC1", "TSPAN7", "SHANK3", "EFNA1", "ADCY4", "MRTFB", "CFI", "EPAS1",
    "OLFM1"
  ),
  `Macrophage` = c(   # 98 genes: 53 tier 1, then 45 tier 2
    "CD163", "STAB1", "MERTK", "C1QC", "VSIG4", "C1QB", "C1QA", "F13A1", "MARCO", "MSR1", "SPI1", "MS4A6A",
    "ITGAM", "LYVE1", "MAFB", "SIGLEC1", "CD86", "FOLR2", "MS4A7", "AIF1", "FCER1G", "FCGR1A", "CD68", "TREM2",
    "SLCO2B1", "LILRB5", "MS4A4A", "TTYH3", "RBPJ", "FPR3", "SLC9A9", "IGSF21", "SLC16A10", "MYO5A", "AP2A2",
    "PSD3", "MAN1A1", "RGL1", "FCGR2B", "GPR34", "FCGBP", "CCL3", "CCL3L3", "C2", "PLD3", "MS4A14", "SCN9A",
    "SLC37A2", "SLAMF8", "TMEM37", "MYO7A", "TSPAN33", "GAS2L3", "CSF1R", "LYZ", "CD14", "FGD2", "CYBB",
    "MTSS1", "SLC1A3", "ADAP2", "CTSS", "IL10RA", "SH2B3", "KYNU", "TFEC", "PRKAG2", "RUNX1", "GRK3", "CPVL",
    "TFRC", "NCKAP1L", "RNASE6", "LILRB1", "C3AR1", "S100A9", "LGALS9", "DOK2", "PARVG", "LY86", "IL10",
    "NLRP3", "RNASE2", "LILRB4", "SIGLEC9", "MPEG1", "MS4A4E", "TRPS1", "CCR1", "OLR1", "CXCL3", "HMOX1",
    "CSF2RA", "CD163L1", "IRF8", "HLA-DQA1", "IRF5", "IFI30"
  ),
  `Monocyte` = c(   # 18 genes: 11 tier 1, then 7 tier 2
    "FCN1", "EREG", "CCR2", "CD300E", "SERPINB2", "ASGR2", "SLC46A2", "LILRA1", "CD1D", "TM4SF20", "PRAM1",
    "S100A9", "LYZ", "CTSS", "CD14", "CSF1R", "RNASE2", "RETN"
  ),
  `Dendritic cell` = c(   # 23 genes: 19 tier 1, then 4 tier 2
    "IDO1", "FLT3", "BATF3", "IRF7", "PLD4", "CLEC9A", "CLEC10A", "CD1C", "CD1E", "CLEC4C", "LILRA4", "XCR1",
    "PTCRA", "PHEX", "CYP2E1", "DRD4", "TLR10", "SMPD3", "CIB2", "CPVL", "IRF8", "HLA-DQA1", "P2RY6"
  ),
  `Neutrophil` = c(   # 16 genes: 16 tier 1, then 0 tier 2
    "S100P", "CXCR2", "FCGR3B", "CXCR1", "CMTM2", "PROK2", "MGAM", "ARG1", "MMP9", "FPR2", "MME", "KCNJ15",
    "CYP4F3", "MGAM2", "BTNL8", "DGAT2"
  ),
  `Basophil` = c(   # 18 genes: 4 tier 1, then 14 tier 2
    "CCR3", "CLC", "ENPP3", "ADCYAP1", "CPA3", "MS4A2", "HDC", "FCER1A", "TPSB2", "TPSD1", "TPSAB1", "RHEX",
    "KIT", "SLC8A3", "CDK15", "SLC38A11", "ADAM12", "RD3"
  ),
  `Mast cell` = c(   # 20 genes: 6 tier 1, then 14 tier 2
    "CTSG", "SIGLEC6", "CMA1", "NRCAM", "VWC2", "LIF", "TPSB2", "MS4A2", "TPSAB1", "CPA3", "SLC18A2", "KIT",
    "IL1RL1", "RGS13", "HDC", "FCER1A", "RHEX", "RD3", "GCSAML", "NTM"
  ),
  `T cell` = c(   # 68 genes: 37 tier 1, then 31 tier 2
    "CD8A", "IL7R", "BCL11B", "CD96", "LCK", "CD8B", "THEMIS", "ITK", "CD6", "CD3D", "CD2", "CD3E", "CD3G",
    "TRAC", "TRBC1", "TRBC2", "CD40LG", "CD5", "GZMK", "ICOS", "TRAT1", "LEF1", "TCF7", "CTLA4", "IL2RA",
    "FOXP3", "ZC3HAV1", "CAMK4", "PBX4", "ZNF831", "SPOCK2", "CDC14A", "NCK2", "KAT2B", "DTHD1", "GPR171",
    "SLAMF1", "CD247", "CD7", "ZAP70", "STAT4", "CDC42SE2", "PIP4K2A", "LEPROTL1", "TXK", "KLRD1", "PRKCQ",
    "RUNX3", "APBA2", "RASA3", "SLFN12L", "SCML4", "OXNAD1", "SAMD3", "PRF1", "RASGRP1", "PYHIN1", "SLA2",
    "GNLY", "IPCEF1", "SLAMF6", "EVL", "MYBL1", "CCL5", "KLRB1", "TMIGD2", "CRTAM", "KRT81"
  ),
  `NK cell` = c(   # 42 genes: 22 tier 1, then 20 tier 2
    "SH2D1B", "KLRF1", "KLRC1", "NCR3", "XCL2", "TRDC", "NCAM1", "XCL1", "EOMES", "NKG7", "FGFBP2", "CD160",
    "GZMA", "NCR1", "TBX21", "GZMH", "KIR2DL4", "B3GNT7", "KLRC2", "CSF2", "CD244", "TRGC1", "GNLY", "PRF1",
    "KLRD1", "CD247", "KLRB1", "CD7", "KRT86", "TXK", "CCL5", "CTSW", "PTGDR", "CMC1", "SAMD3", "ZAP70",
    "PTPN4", "STAT4", "EVL", "FAM177A1", "TMIGD2", "CLIC3"
  ),
  `B cell` = c(   # 24 genes: 16 tier 1, then 8 tier 2
    "BLK", "BANK1", "TNFRSF13C", "FCRL1", "PAX5", "MS4A1", "SPIB", "CXCR5", "CD22", "CD19", "FCRLA", "CD24",
    "CR2", "IGHD", "NIBAN3", "P2RX5", "POU2AF1", "CD79A", "IGHM", "GNG7", "TP53INP1", "RHBDD1", "DCC",
    "RASSF6"
  ),
  `Plasma cell` = c(   # 45 genes: 35 tier 1, then 10 tier 2
    "IGHG1", "IGKC", "IGHA1", "JCHAIN", "SDC1", "MZB1", "FKBP11", "CD38", "TNFRSF17", "IGHG3", "IGHA2",
    "DERL3", "IGHG2", "IGLC3", "IGHG4", "IGLC2", "TXNDC5", "XBP1", "GNB3", "IL5RA", "PLPP5", "HSD17B8", "MANF",
    "SIL1", "EHMT1", "SYVN1", "TAPBPL", "EDEM2", "DERL1", "LMAN2", "SEC61A1", "BHLHA15", "PSAT1", "PRSS16",
    "MESP1", "POU2AF1", "CD79A", "IGHM", "FAAH2", "TP53INP1", "PDK1", "TMEM163", "RHBDD1", "FCRL5", "RASSF6"
  ),
  `Erythrocyte` = c(   # 20 genes: 20 tier 1, then 0 tier 2
    "HBB", "HBA1", "HBA2", "HBD", "AHSP", "ALAS2", "HBQ1", "HBM", "EPB42", "SLC4A1", "CA1", "GYPA", "GYPB",
    "RHAG", "TRIM58", "RUNDC3A", "PDZK1IP1", "HEMGN", "KRT1", "GLRX5"
  )
)

## ---- markers-check
used_file <- file.path(res_dir, "_export_from_rds", py_label, "canonical_markers.csv")
if (file.exists(used_file)) {
  used <- fread(used_file)
  marker_check <- rbindlist(lapply(names(canonical_markers_17), function(ct) {
    u <- used[cell_type == ct, gene]
    data.table(cell_type = ct, genes_on_this_page = length(canonical_markers_17[[ct]]), genes_used_by_run = length(u),
               same_genes = setequal(u, canonical_markers_17[[ct]]))
  }))
  fwrite(marker_check, file.path(r_out, "marker_lists_page_vs_run.csv"))
  marker_check
} else cat("The run's exported marker file was not found:", used_file, "\n")

## ---- panel-coverage
cm_panel <- fread(file.path(n_dir, "canonical_markers_on_panel.csv"))
cm_panel[, pct_on_panel := round(100 * n_on_panel / n_markers, 1)]
panel_cov <- cm_panel[, .(cell_type, markers_in_list = n_markers, found_on_6K_panel = n_on_panel, pct_on_panel)]
fwrite(panel_cov, file.path(r_out, "markers_found_on_panel_per_celltype.csv"))
panel_cov

## ---- found-smc
found <- setNames(lapply(cm_panel$on_panel, function(x) if (is.na(x) || x == "") character(0) else strsplit(x, ", ", fixed = TRUE)[[1]]),
                  cm_panel$cell_type)
r_vector <- function(ct) {                       # prints e.g.  smooth_muscle_found_in_Control <- c("ACTA2", ...)
  g <- paste0('"', found[[ct]], '"')
  lines <- split(g, ceiling(seq_along(g) / 8))
  paste0(tolower(safe_name(ct)), "_found_in_", study, " <- c(  # ", length(g), " of ", cm_panel[cell_type == ct, n_markers], " markers\n  ",
         paste(vapply(lines, paste, "", collapse = ", "), collapse = ",\n  "), "\n)")
}
writeLines(vapply(names(found), r_vector, ""), file.path(r_out, "markers_found_on_panel_as_R_vectors.R"))
cat(r_vector(grep("^Smooth", names(found), value = TRUE)[1]), "\n")

## =============================================================================
## Further analyses kept in this script only (not shown on the workbook page)
## =============================================================================

## ---- heatmap helpers
## simplified heatmap: clusters (a, b, c, ...) on the x axis, one colour key, no extra annotation bars
## (skipped if the file already exists and is newer than the table it is drawn from, given as src)
simple_heatmap <- function(m, title, file, key = "z-score", limits = c(-2.5, 2.5), numbers = FALSE,
                           show_rows = nrow(m) <= 120, src = NULL) {
  if (!is.null(src) && file.exists(file) && file.mtime(file) >= max(file.mtime(src))) {
    message(basename(file), ": already made from the same results - not redrawn"); return(invisible(file))
  }
  d <- data.table(row = factor(rep(rownames(m), ncol(m)), levels = rev(unique(rownames(m)))),
                  cluster = factor(rep(colnames(m), each = nrow(m)), levels = colnames(m)),
                  v = as.vector(m))
  p <- ggplot(d, aes(cluster, row, fill = pmax(pmin(v, limits[2]), limits[1]))) +
    geom_tile(colour = "white", linewidth = 0.2) +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = limits, name = key) +
    scale_x_discrete(position = "top") + labs(x = "cluster", y = NULL, title = title) +
    theme_minimal(base_size = 10) +
    theme(panel.grid = element_blank(), axis.text.x = element_text(face = "bold", size = 11),
          plot.title = element_text(size = 10, face = "bold"))
  if (numbers) p <- p + geom_text(aes(label = sprintf("%.2f", v)), size = 2.6)
  if (!show_rows) p <- p + theme(axis.text.y = element_blank())
  h <- if (show_rows) max(3, 0.15 * nrow(m) + 1.8) else 7
  ggsave(file, p, width = max(6, 0.45 * ncol(m) + 4), height = min(h, 30), dpi = dpi, bg = "white", limitsize = FALSE)
  invisible(file)
}
## z-score table written by the Python run (gene, gene_set, one column per cluster) -> matrix
z_matrix <- function(f) {
  z <- fread(f)
  m <- as.matrix(z[, !c("gene", "gene_set"), with = FALSE])
  rownames(m) <- make.unique(z$gene)
  m
}

## ---- score-heatmap
sc <- fread(file.path(n_dir, "06_heatmaps", "celltype_score_17celltypes_x_cluster.csv"))
sc_m <- as.matrix(sc[, -1]); rownames(sc_m) <- sc$cell_type
sc_m <- sc_m[rowSums(is.na(sc_m)) == 0, , drop = FALSE]
simple_heatmap(sc_m, paste0(study, ": cell-type score of each cluster"),
               file.path(r_out, "01_celltype_score_heatmap.png"), key = "score", limits = c(-1.5, 1.5), numbers = TRUE,
               src = file.path(n_dir, "06_heatmaps", "celltype_score_17celltypes_x_cluster.csv"))

## ---- suggestion
fread(file.path(n_dir, "06_heatmaps", "suggested_celltype_per_cluster_CHECK_BEFORE_USE.csv"))

## ---- marker-heatmaps
cdir <- file.path(n_dir, "06_heatmaps", "canonical_17celltypes")
hm_files <- character(0)
for (i in seq_along(canonical_markers_17)) {
  ct <- names(canonical_markers_17)[i]
  zf <- file.path(cdir, sprintf("%02d_%s_zscore.csv", i, safe_name(ct)))
  if (!file.exists(zf)) next                                   # no marker of this cell type on the panel
  hm_files[ct] <- simple_heatmap(z_matrix(zf), paste0(study, ": ", ct, " markers on the panel"),
                                 file.path(r_out, sprintf("02_markers_%02d_%s.png", i, safe_name(ct))), src = zf)
}
uf <- file.path(n_dir, "06_heatmaps", "unique_genes", "unique_top_genes_all_clusters_zscore.csv")
if (file.exists(uf)) {
  zu <- fread(uf)[, rank := seq_len(.N), by = gene_set][rank <= 5][, rank := NULL]   # top 5 unique genes per cluster
  mu <- as.matrix(zu[, !c("gene", "gene_set"), with = FALSE]); rownames(mu) <- make.unique(zu$gene)
  simple_heatmap(mu, paste0(study, ": top 5 unique genes of each cluster"), file.path(r_out, "03_unique_genes_top5.png"), src = uf)
}

message("Done: ", n_used, " clusters; maps, heatmaps and tables in ", r_out)



## #############################################################################
## CELL TYPING: naming the clusters of the finished run (InSituType is NOT run again)
## #############################################################################
## Reads the run's own outputs in n_dir (N14) and writes everything to <set_dir>/Celltyping_Results/ (300 dpi).
##   Step 1  the markers expressed in each cluster, list by list: smooth muscle, endothelial and fibroblast markers as
##           selected by eye on the dot plots (ct_hand), then the other 14 lists by the same reading, written as a rule
##   Step 2  the markers of every cluster arranged as they are read: largest dots first, then the next dot size, and within
##           each dot size from the reddest to the least red
##   Step 3  the name of each cluster from the list with the most, largest and reddest specific markers (ct_spec)
##   Step 4  the unique genes of each cluster (FindAllMarkers, ranked by pct.1, top N chosen to keep the lncRNA probes)
##   Step 5  tables, workbook, and every map, heatmap and dot plot labelled by cell type and by cell subtype
## Packages: data.table, ggplot2, openxlsx

## ---- ct-settings
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(openxlsx) })
ct_dir       <- file.path(set_dir, "Celltyping_Results")               # all cell-typing results (TAA_set2_without_high_transcript/Celltyping_Results)
ct_cap_read  <- 18                                                      # dot-plot values read (z and % are the same at every cap)
size_breaks  <- ct_cap_read * c(1, 0.75, 0.5, 0.25)                     # dot-size classes of the legend: 18, 13.5, 9, 4.5 %
topn_sweep   <- c(5, 7, 10, 50, 100, 150, 200, 250, 300)                # top-N values tested for the unique genes
n_unique_plot <- 20                                                     # unique genes plotted per cluster
caps_ct      <- c(10, 12, 15, 18)                                       # dot-size caps of the cell-typing dot plots
lnc_genes    <- c("LINC02398", "AC005332.9", "AC024901.1-1", "AC024901.1-2", "AC024901.1-3")
ct_types     <- c("Smooth muscle", "Pericyte", "Fibroblast", "Adipocyte", "Mesothelial", "Endothelial", "Macrophage",
                  "Monocyte", "Dendritic cell", "Neutrophil", "Basophil", "Mast cell", "T cell", "NK cell", "B cell",
                  "Plasma cell", "Erythrocyte")
hand_types   <- c("Smooth muscle", "Endothelial", "Fibroblast")         # read by eye, in this order
dot_cols     <- c("#2166AC", "#D9D9D9", "#B2182B")                       # the colour scale of the run's dot plots
dir.create(ct_dir, recursive = TRUE, showWarnings = FALSE)

## ---- ct-hand
## The markers expressed in each cluster, read on THIS run's dot plots (dotplot_18%) for smooth muscle cells, endothelial
## cells and fibroblasts, with the eye of the TAA selection (TAA_Script4_Unsupervised_InSituType_Dec23.R, ct_hand_text):
## a marker is kept in a cluster where its dot is red, of visible size and among the reddest clusters for the gene.
## Written as numbers, that eye is z >= 0.74, detected in >= 4.4 % of the cluster's cells and rank <= 4 among the 14
## clusters (the 10th, 10th and 90th percentiles of the TAA selection; they reproduce 80 % of it). Every list was then
## checked by eye on the plots. Genes are in the order of the marker list and are used exactly as written.
ct_hand_text <- list(
  `Smooth muscle` = list(
    a = "DES, SLC22A3, HSPA2, FEZ1, SGCB, GLDN, ACTG2, SORBS1, PDE3A, ITGB1, PDE1A, HEY2, YAP1",
    b = "KALRN, CDH13, MYO1D, HSPA2, FBXO32, BMPR1B, TNFRSF12A, CD151, GFPT1, ITGA3, TPM2, NTRK3, NDUFA4L2, PDGFA, CSPG4, PDE1A, PDE5A, TEAD3, ADIRF, CNTN4, CRIP1, MAP3K20",
    c = "ST6GAL2, CDH13, GFPT1, MYEF2, CFL2, SYNPO2, ENAH, PRKG1, PDE1A, HEY2, TEAD3, ITGA1",
    d = "ITGA8, DES, RAMP1, ST6GAL2, MYO1D, FEZ1, INHBA, CLIC4, TNFRSF12A, CD151, THRB, EXT1, GFPT1, MYEF2, TAGLN, ACTA2, MYH11, MYL9, TPM2, ACTG2, RGS5, SORBS1, RCAN2, TPM1, FLNA, ENAH, EDIL3, NTRK3, MSRB3, FHL1, ITGB1, C11orf96, PPP1R12B, HCFC1R1, MORF4L2",
    e = "DES, RAMP1, SLC22A3, KALRN, ST6GAL2, BMPR1B, INHBA, CLIC4, TNFRSF12A, THRB, GLDN, ITGA3, ACTA2, ACTG2, ENAH, NTRK3, SORT1, CSPG4, PPP1R12B, PDE5A, CNTN4, VCL, HCFC1R1, YAP1, MORF4L2",
    f = "MAP3K20",
    g = "CFL2, CAP2",
    h = "TNFRSF11B, CDH13, FBXO32, SGCB, CLIC4, TNFRSF12A, CD151, EXT1, GFPT1, ITGA3, TAGLN, ACTA2, MYL9, SYNPO2, TPM2, ACTG2, RGS5, RCAN2, FLNA, EDIL3, NDUFA4L2, FHL1, ITGB1, PDGFA, C11orf96, ADIRF, ITGA1, VCL, SLC25A4, CRIP1, COL4A1, MORF4L2",
    i = "GLDN, ANGPT1, PRKG1",
    j = "TNFRSF11B, MYO1D, FBXO32, EXT1, RCAN2, EDIL3, NTRK3, CAP2, ADIRF, ITGA1, MORF4L2",
    k = "ITGA8, RAMP1, KALRN, BMPR1B, INHBA, THRB, MYH11, MYL9, CARMN, RGS5, SORBS1, PDE3A, DMD, MSRB3, FHL1, HEY2, PDE5A, TEAD3, VCL, HCFC1R1, SLC25A4, COL4A1",
    l = "SLC22A3, LMO7, HSPA2, FEZ1, INHBA, THRB, EXT1, CFL2, PDE3A, DMD, NDUFA4L2, PRKG1, PDE5A, HCFC1R1, YAP1",
    m = "LMO7, TNFRSF11B, HSPA2, SGCB, CLIC4, MYEF2, NTRK3, PPP1R12B, CACNA1C, MAP3K20",
    n = "NDUFA4L2"),
  Endothelial = list(
    a = "PTPRM, ITGB4, RAPGEF4, EPAS1",
    b = "NOS3, HSPG2, RASGRF2",
    c = "MMRN1, PALMD, PTPRM, ZNF521, IFI27",
    d = "",
    e = "ERG, HEY1, PALMD, HSPG2, RAPGEF3",
    f = "VWF, PLVAP, CLEC14A, NOS3, LDB2, RAMP3, LIFR, CALCRL, PTPRM, PLPP1, ID1, DIPK2B, TCF4, PLAT, IFI27, EPAS1",
    g = "MMRN1, CLEC14A, NOS3, ADGRL4, RAMP3, LIFR, RASGRF2, ITGA6, RAPGEF4, IFI27, RAPGEF3, OLFM1",
    h = "EPB41L4A, HSPG2, TCF4",
    i = "CCL21, LDB2, LIFR, SPRY1, EPB41L4A, PLAT, EPAS1",
    j = "NOS3, HEY1, ADGRL4, DOCK9, EPB41L4A, PLPP1, HSPG2, ID1, EPAS1",
    k = "ERG, ITGA6",
    l = "MMRN1, RASGRF2",
    m = "KDR, HEY1, RAPGEF4",
    n = "VWF, PECAM1, FLT1, ACKR1, PLVAP, CLDN5, KDR, HEY1, LDB2, ADGRL4, RAMP3, DOCK9, SPRY1, NOTCH4, ITGA6, ID1, DIPK2B, IFI27"),
  Fibroblast = list(
    a = "APOD, COL6A3, PCOLCE, CTSK, LAMB1",
    b = "LAMB1, GATA6, SNAI2, PTPN13, PRICKLE2",
    c = "CXCL14, PLA2G2A, LOX, IGF1, MFAP2, PLPP3, MEIS1, PTPN13",
    d = "SPON1, DCLK1, SPOCK1, PMP22",
    e = "TWIST2, COL6A3, GAS1, PCOLCE2, IGF1, MXRA8, F3, CTSF",
    f = "DCN, CXCL14, LUM, APOD, FBLN1, SFRP2, CFD, FGF7, BOC, C1S, DCLK1, PCOLCE, SPOCK1, CTSK, NNMT, PMP22, MEIS1, CTSF, SERPINE2, PTPN13, OSMR",
    g = "APOD, SFRP2, FGF7, DCLK1, CTSF, HSD11B1",
    h = "FBN1, FBLN1, MMP2, COL6A3, C1S, PCOLCE2, MFAP2, MXRA8, LRP1, LAMB1, NNMT",
    i = "DCN, LUM, MFAP5, APOD, SFRP2, CFD",
    j = "MMP2, GAS1, PCOLCE2, MXRA8, NNMT, SNAI2, PLPP3, HSD11B1",
    k = "FBN1, MFAP5, C1S, SPON1, GAS1, LOX, HSD11B1",
    l = "TWIST2, MFAP5, MMP2, NEGR1, COL6A3, LOX, MFAP2, CTSK, OSMR",
    m = "NEGR1, FGF7, PCOLCE2, LOX, MFAP2, MXRA8, PMP22, HSD11B1, PRICKLE2",
    n = "LUM, SFRP2, CFD, BOC, PCOLCE, IGF1, SNAI2, PMP22, PLPP3, CYGB"))
## spelling of a gene as written in the list -> name in the marker list and on the panel: none here (every gene is
## written as in the marker lists). Genes are separated by commas or spaces.
ct_hand_spelling <- character(0)
ct_hand <- rbindlist(lapply(names(ct_hand_text), function(ct) rbindlist(lapply(names(ct_hand_text[[ct]]), function(k) {
  g <- strsplit(ct_hand_text[[ct]][[k]], "[,[:space:]]+")[[1]]; g <- g[nzchar(g)]
  if (!length(g)) return(NULL)                                         # no marker of this list selected in this cluster
  data.table(cell_type = ct, cluster = k, gene_as_written = g, gene = ifelse(g %in% names(ct_hand_spelling), ct_hand_spelling[g], g))
}))))
ct_hand <- unique(ct_hand, by = c("cell_type", "cluster", "gene"))

## ---- ct-spec
## The name of each cluster (Step 3), written from the evidence of Steps 1-2 (tables 'naming evidence' and 'check').
## n_cells: the number of cells of each cluster in this run (cells_cluster.csv); NA = not yet written. When it is
## given, it guards against applying these names to another clustering; when NA, the script fills it from the run
## and prints it, so that it can be copied here.
## TAA set 2 without S1_sec01 (5 tissue sections, S1_sec02 to S1_sec06): 10 of the 14 clusters carry the smooth muscle
## set; the 4 others are fibroblasts (f), endothelial-like cells (g), macrophages (n) and plasma cells (i).
## SMC1-SMC6 are clear SMC clusters; SMC7-SMC10 (l, c, j, m) are weak calls (few markers, few or no FindAllMarkers genes).
ct_spec <- data.table(
  cluster  = c("d", "h", "k", "b", "e", "a", "l", "c", "j", "m", "f", "g", "n", "i"),
  n_cells  = NA_integer_,
  family   = c(rep("SMC", 10), "Fib", "EC", "Macrophage", "Plasma"),
  code     = c(paste0("SMC", 1:10), "Fib", "EC", "Mac", "Plasma"),
  full     = c(rep("Smooth muscle cells", 10), "Fibroblasts", "Endothelial cells", "Macrophages", "Plasma cells"),
  list     = c(rep("Smooth muscle", 10), "Fibroblast", "Endothelial", "Macrophage", "Plasma cell"),
  state    = c("Contractile SMCs (ACTA2+ MYH11+ ITGA8+ CCN1+ HSPB1+)",
               "Modulated matrix SMCs (MGP+ BGN+ FN1+ SERPINE1+ THBS2+)",
               "Contractile SMCs (KALRN+ ITGA8+ MYH11+ PDE3A+)",
               "Matrix SMCs (COL6A2+ MGP+ FN1+ OGN+ CSPG4+)",
               "FBLN5+ PPP1R12B+ SMCs (AC024901.1-1+)",
               "SMCs (DES+ SLC22A3+ GJA1+ MEF2C+)",
               "Low-transcript SMC-like cells (LMO7+ CFL2+)",
               "SMC-like cells (CALD1+)",
               "SMC-like cells (MGP+ BGN+ TPM2+)",
               "SMC-like cells (PPP1R12B+ ROR1+)",
               "Adventitial fibroblasts with immediate-early genes (DCN+ CFD+ FBLN1+ FOSB+ IL6+)",
               "EC-like cells (LIFR+ MMRN1+ CLEC14A+)",
               "Macrophages (STAB1+ C1Q+ CD74+ HLA-DR+)",
               "Plasma cells (IgG+ IgK+ JCHAIN+)"),
  rests_on = c(
    "MSRB3, MYEF2, TNFRSF12A, RAMP1, INHBA, CLIC4, ACTG2, RGS5, ITGA8, ACTA2: 35 SMC markers selected, 12 reddest in d; pericyte genes shared with SMCs (ITGA7, RGS5, MCAM, HIGD1B) also red; FindAllMarkers led by CCN1, ACTA2, HSPB1, MYL9, CCN2, ITGA8, MYH11",
    "TNFRSF11B, PDGFA, COL4A1, CRIP1, SLC25A4, NDUFA4L2, CD151, ITGB1, FBXO32, ITGA1: 32 SMC markers selected, 20 reddest in h, the strongest SMC set of the run; 11 fibroblast markers also selected (MMP2, LRP1, C1S, FBN1, COL6A3), and pericyte genes (C1QTNF1, COL4A2, NOTCH3) red; FindAllMarkers led by FN1, MGP, BGN, SERPINE1, CLU, LTBP2, VCAN, MMP2, THBS2, COL1A2, TIMP1 (close call between modulated SMC and fibroblast)",
    "PDE3A, HEY2, KALRN, HCFC1R1, SORBS1, MYH11, CARMN, MSRB3, BMPR1B, TEAD3: 22 SMC markers selected, 7 reddest in k; FindAllMarkers led by KALRN, MYH11, ITGA8, MYL9",
    "BMPR1B, CSPG4, CNTN4, NTRK3, PDE1A, MYO1D, PDE5A, FBXO32, MAP3K20, ITGA3: 22 SMC markers selected, 7 reddest in b; FindAllMarkers led by FN1, MGP, COL6A2, BGN, OGN, CDH11, ADIRF",
    "ST6GAL2, VCL, SORT1, PDE5A, GLDN, KALRN, CNTN4, HCFC1R1, CSPG4, PPP1R12B: 25 SMC markers selected, 4 reddest in e; FindAllMarkers led by FBLN5, ACTA2, PPP1R12B, S100A6, with the lncRNA probe AC024901.1-1",
    "DES, GLDN, HSPA2, SLC22A3, FEZ1, YAP1, ACTG2, HEY2, SGCB, SORBS1: 13 SMC markers selected, 5 reddest in a; T-cell (KLRB1, ICOS, FOXP3) and plasma-cell genes also red in small dots; FindAllMarkers led by MYL9, TAGLN, MYH11, CARMN, GJA1, SLC22A3, HCN1, MEF2C",
    "LMO7, YAP1, CFL2, DMD, THRB, EXT1, PRKG1, PDE5A, HSPA2, SLC22A3: 15 SMC markers selected, 8 reddest in l; no significant FindAllMarkers gene (weak call)",
    "GFPT1, TEAD3, ENAH, SYNPO2, PDE1A, HEY2, CDH13, MYEF2, PRKG1, CFL2: 12 SMC markers selected, 4 reddest in c; macrophage genes (MARCO, CSF2RA, MERTK, CSF1R) also red; 3 FindAllMarkers genes: CALD1, ATP5IF1, PRIM2 (weak call)",
    "EDIL3, RCAN2, MYO1D, NTRK3, ITGA1, MORF4L2, FBXO32, ADIRF, TNFRSF11B, CAP2: 11 SMC markers selected, 2 reddest in j; 9 endothelial markers (NOS3, ID1, DOCK9, HSPG2, ADGRL4, EPAS1, HEY1) about as strong; 3 FindAllMarkers genes: MGP, BGN, TPM2 (weak call)",
    "CACNA1C, PPP1R12B, TNFRSF11B, SGCB, LMO7, MAP3K20, HSPA2, MYEF2, NTRK3, CLIC4: 10 SMC markers selected, 2 reddest in m; fibroblast genes (MXRA8, PMP22, NEGR1, LOX) as strong; 12 FindAllMarkers genes led by PPP1R12B, ROR1, BMPR1A, NISCH (weak call)",
    "FBLN1, OSMR, SERPINE2, NNMT, DCN, PCOLCE, FGF7, CFD, APOD, DCLK1: 21 fibroblast markers selected, 10 reddest in f; 16 endothelial markers also selected (TCF4, CALCRL, PLAT, PLVAP, VWF), as from the vasa vasorum; FindAllMarkers led by IL6, MT2A, NR4A1, FOSB, CFD, DCN, KLF2, EGR1, SOCS3",
    "MMRN1, LIFR, CLEC14A, OLFM1, RAPGEF4, RAPGEF3, RASGRF2, ITGA6, IFI27, ADGRL4: 12 endothelial markers selected, 6 reddest in g; macrophage (FCGR2B, KYNU, CSF1R) and T-cell genes also red; FindAllMarkers genes off target (STMN2, BCHE, APOA1, MYL7, CRH, MOG, KRT14) with NDUFA3 and PTEN in many cells (weak call)",
    "STAB1, CD14, C1QA, C1QB, MS4A7, C1QC, F13A1, SLCO2B1, CCL3, LYZ: 45 macrophage markers expressed, 40 reddest in n; endothelial genes (NOTCH4, ACKR1, PECAM1, CLDN5, VWF, FLT1, KDR) also red in n, 16 of them reddest there; FindAllMarkers led by CD74, HLA-DRA, HLA-DRB, STAB1, SRGN, C1QA, C1QB, C1QC, F13A1, MS4A7, CD14",
    "IGHG1/2, IGKC, IGLC1/2, IGHA1, JCHAIN, IGHM, EDEM2, MESP1, MANF, SDC1: 17 plasma-cell markers expressed, 15 reddest in i; FindAllMarkers led by IGKC, IGHG1/2, IGLC1/2, JCHAIN"))
fam_cols <- c(SMC = "#0067A5", EC = "#BE0032", Fib = "#F38400", Macrophage = "#8DB600", Plasma = "#604E97")
sub_cols <- c(SMC1 = "#08306B", SMC2 = "#08519C", SMC3 = "#2171B5", SMC4 = "#4292C6", SMC5 = "#6BAED6",
              SMC6 = "#00838F", SMC7 = "#4DB6AC", SMC8 = "#80CBC4", SMC9 = "#9ECAE1", SMC10 = "#C6DBEF",
              Fib = "#F38400", EC = "#BE0032", Mac = "#8DB600", Plasma = "#604E97")

## ---- ct-read
## the run's clusters, dot-plot values of the 17 lists, mean expression and detection of every gene, FindAllMarkers
cc_all <- fread(file.path(n_dir, "cells_cluster.csv"))
cc_all[, cluster := as.character(cluster)]
n_obs <- cc_all[, .N, by = cluster]
chk <- merge(ct_spec[, .(cluster, n_cells)], n_obs, by = "cluster", all = TRUE)
if (anyNA(chk$N) || anyNA(chk$cluster) || any(!is.na(chk$n_cells) & chk$n_cells != chk$N))
  stop("ct_spec does not match the clusters of this run:\n", paste(capture.output(print(chk)), collapse = "\n"))
if (anyNA(ct_spec$n_cells)) {                          # filled from the run; copy these numbers into ct_spec to guard the names
  ct_spec[n_obs, on = "cluster", n_cells := i.N]
  message("n_cells filled from cells_cluster.csv - copy into ct_spec:  n_cells = c(",
          paste0(ct_spec$n_cells, "L", collapse = ", "), ")")
}
lv_abc <- sort(unique(cc_all$cluster))
lab_code  <- setNames(ct_spec$code, ct_spec$cluster)
lab_state <- setNames(paste0(ct_spec$code, ": ", ct_spec$state), ct_spec$cluster)
lab_fam   <- setNames(ct_spec$family, ct_spec$cluster)
dd <- file.path(n_dir, paste0("dotplot_", ct_cap_read, "%"))
V <- rbindlist(lapply(seq_along(ct_types), function(i) {
  f <- file.path(dd, sprintf("%02d_%s_values.csv", i, safe_name(ct_types[i])))
  if (!file.exists(f)) return(NULL)
  x <- fread(f); data.table(cell_type = ct_types[i], list_pos = seq_len(nrow(x)), gene = x$features.plot,
                            cluster = as.character(x$id), z = x$avg.exp.scaled, pct = x$pct.exp)
}))
stopifnot("no dot-plot values found in dotplot_18%" = nrow(V) > 0)
V[, list_pos := match(gene, unique(gene)), by = cell_type]
V[, size_class := 5L - findInterval(pct, rev(size_breaks))]            # 1 = largest dot (>= 18 %) ... 5 = smallest (< 4.5 %)
V[, z_rank := frank(-z, ties.method = "min"), by = .(cell_type, gene)]   # 1 = reddest cluster for this gene
V[, reddest := z_rank == 1L]
V[, n_lists := uniqueN(cell_type), by = gene]                            # genes in more than one list (e.g. ACTA2)
mean_log <- fread(file.path(n_dir, "05_findallmarkers", "mean_logexpr_gene_x_cluster.csv"))
pct_tab  <- fread(file.path(n_dir, "05_findallmarkers", "pct_expressing_gene_x_cluster.csv"))
fam <- fread(file.path(n_dir, "05_findallmarkers", "FindAllMarkers_significant.csv"))
fam[, cluster := as.character(cluster)]
missing_hand <- ct_hand[!V, on = .(cell_type, cluster, gene)]
if (nrow(missing_hand)) warning("hand-picked genes not in the dot-plot values: ", paste(missing_hand$gene, collapse = ", "))

## ---- ct-step1
## Step 1. Smooth muscle, endothelial and fibroblast markers: the genes selected by eye (ct_hand).
## The reading is then written as a rule, from the values of those genes in their clusters:
##   z_min   : 10th percentile of their scaled expression (z)
##   pct_min : 10th percentile of their detection (% of the cluster's cells)
##   rank_max: 90th percentile of their rank among the clusters (1 = reddest)
## and the rule (z >= z_min, % >= pct_min, rank <= rank_max) selects the markers of the other 14 lists.
H <- merge(ct_hand, V, by = c("cell_type", "cluster", "gene"))
rule <- list(z_min    = floor(quantile(H$z, 0.10) * 10) / 10,
             pct_min  = floor(quantile(H$pct, 0.10) * 2) / 2,
             rank_max = ceiling(quantile(H$z_rank, 0.90)))
passes <- function(d) d$z >= rule$z_min & d$pct >= rule$pct_min & d$z_rank <= rule$rank_max
V[, rule_pass := passes(V)]
V[, hand := FALSE][H, on = .(cell_type, cluster, gene), hand := TRUE]
V[, selected := fifelse(cell_type %in% hand_types, hand, rule_pass)]
V[, selected_by := fifelse(cell_type %in% hand_types, "selected by eye", "rule calibrated on the selection by eye")]
## how well the rule reproduces the selection by eye (the three lists read by eye)
rule_check <- V[cell_type %in% hand_types, .(selected_by_eye = sum(hand), passing_rule = sum(rule_pass),
                                             both = sum(hand & rule_pass)), by = cell_type]
rule_check[, `:=`(pct_of_eye_reproduced = round(100 * both / selected_by_eye), pct_of_rule_chosen_by_eye = round(100 * both / passing_rule))]
rule_tab <- data.table(parameter = c("z_min", "pct_min", "rank_max"), value = unlist(rule),
                       meaning = c("scaled expression (z across the clusters) at least", "detected in at least this % of the cluster's cells",
                                   "among the reddest clusters for the gene, rank at most (1 = reddest)"))

## ---- ct-step2
## Step 2. The selected markers arranged as they are read: largest dot class first (>= 18 %, then 13.5-18, 9-13.5,
## 4.5-9, < 4.5 %), and within each class from the reddest (highest z) to the least red.
S <- V[selected == TRUE]
setorder(S, cell_type, cluster, size_class, -z, -pct)
S[, order_in_cluster := seq_len(.N), by = .(cell_type, cluster)]
size_lab <- c("1" = ">= 18 %", "2" = "13.5-18 %", "3" = "9-13.5 %", "4" = "4.5-9 %", "5" = "< 4.5 %")
S[, size := size_lab[as.character(size_class)]]
step_reading <- S[, .(cell_type, cluster, order_in_cluster, gene, size, z = round(z, 2), pct = round(pct, 1),
                      reddest_in_this_cluster = reddest, z_rank, in_n_lists = n_lists, selected_by)]
arranged <- S[, .(n = .N, n_reddest = sum(reddest), n_large = sum(size_class <= 2),
                  genes = paste(fifelse(reddest, paste0(gene, "*"), gene), collapse = ", ")), by = .(cell_type, cluster)]

## ---- ct-step3
## Step 3. Evidence for the name of each cluster: per list, the selected markers, those reddest here, those with a
## large dot (>= 13.5 %), and a strength = z (0-2.5) x dot size (% / 18, at most 1), summed over the 10 strongest
## markers that belong to this list only: shared genes (ACTA2, TAGLN in the SMC and pericyte lists) do not decide
## between two lists, and a long list does not win by its length.
S[, strength := pmin(pmax(z, 0), 2.5) * pmin(pct, ct_cap_read) / ct_cap_read]
ev_list <- S[, .(selected = .N, reddest_here = sum(reddest), large_dots = sum(size_class <= 2),
                 strength_specific = round(sum(head(sort(strength[n_lists == 1], decreasing = TRUE), 10)), 2)), by = .(cluster, cell_type)]
setorder(ev_list, cluster, -strength_specific, -reddest_here)
ev_list[, rank_in_cluster := seq_len(.N), by = cluster]
ev_top <- ev_list[, .(strongest_list = cell_type[1], strength_1 = strength_specific[1], next_list = cell_type[2],
                      strength_2 = strength_specific[2]), by = cluster]
ct_check <- merge(ct_spec[, .(cluster, code, state, list)], ev_list[, .(cluster, list = cell_type, rank_of_naming_list = rank_in_cluster,
                                                                         strength_specific, reddest_here)],
                  by = c("cluster", "list"), all.x = TRUE)
ct_check <- merge(ct_check, ev_top, by = "cluster")
ct_check[, status := fifelse(rank_of_naming_list == 1, "OK: the naming list is the strongest",
                             paste0("CHECK: the naming list ranks ", rank_of_naming_list, "; ", strongest_list, " ranks first"))]
setcolorder(ct_check, c("cluster", "code", "state", "list", "rank_of_naming_list", "status"))
ct_check <- ct_check[match(ct_spec$cluster, cluster)]

## ---- ct-step4
## Step 4. Unique genes (FindAllMarkers): significant genes of each cluster ranked by pct.1 (ties by avg_log2FC); a
## gene is unique to a cluster when it is in that cluster's top N and in no other cluster's top N. The top N is the
## smallest value of the sweep at which every lncRNA probe significant in a cluster is a unique gene of that cluster.
setorderv(fam, c("cluster", "pct.1", "avg_log2FC"), c(1, -1, -1))
fam[, rank_pct1 := seq_len(.N), by = cluster]
unique_at <- function(N) { t <- fam[rank_pct1 <= N]; t[, k := uniqueN(cluster), by = gene]; t[k == 1][, k := NULL][] }
sweep <- rbindlist(lapply(topn_sweep, function(N) { u <- unique_at(N)
  merge(data.table(cluster = lv_abc), u[, .(unique_genes = .N, lnc_captured = paste(intersect(lnc_genes, gene), collapse = ", "),
                                            genes = paste(gene, collapse = ", ")), by = cluster], all.x = TRUE)[, top_N := N] }))
sweep[is.na(unique_genes), `:=`(unique_genes = 0L, lnc_captured = "", genes = "")]
setcolorder(sweep, c("top_N", "cluster"))
lnc_sig <- fam[gene %in% lnc_genes]
## for each N of the sweep: how many of the significant lncRNA probes are a unique gene of one cluster (all its signal in
## one group). The N used makes the most probes unique (all of them if possible): the largest N of the first run of
## such values, so that the probes stay in one cluster with as many unique genes as possible.
lnc_n_unique <- vapply(topn_sweep, function(N) { u <- unique_at(N); sum(unique(lnc_sig$gene) %in% u$gene) }, 1L)
lnc_ok_at <- lnc_n_unique == max(lnc_n_unique)
w <- which(lnc_ok_at); first_run <- w[cumsum(c(1, diff(w) != 1)) == 1]
top_n_unique <- topn_sweep[max(first_run)]
if (nrow(lnc_sig) && max(lnc_n_unique) < uniqueN(lnc_sig$gene))
  message("lncRNA probes significant: ", paste(unique(lnc_sig[, paste0(gene, " in ", cluster)]), collapse = ", "),
          "; at most ", max(lnc_n_unique), " of ", uniqueN(lnc_sig$gene), " can be unique to one cluster; top N = ", top_n_unique, " is used")
uniq <- unique_at(top_n_unique)
## a unique gene is dropped from the plot when it is also red in another cluster (scaled mean expression z >= 1 there)
ml <- melt(mean_log, id.vars = "gene", variable.name = "cluster", value.name = "mlog")[, cluster := as.character(cluster)]
ml[, zl := { s <- sd(mlog); if (is.na(s) || s == 0) 0 else (mlog - mean(mlog)) / s }, by = gene]
pt <- melt(pct_tab, id.vars = "gene", variable.name = "cluster", value.name = "frac")[, cluster := as.character(cluster)]
red_elsewhere <- function(g, k) ml[gene == g & cluster != k, any(zl >= 1)]
uniq[, red_in_other_cluster := mapply(red_elsewhere, gene, cluster)]
uniq_plot <- uniq[!gene %in% lnc_genes & red_in_other_cluster == FALSE][, .SD[seq_len(min(.N, n_unique_plot))], by = cluster]
lnc_table <- rbindlist(lapply(lnc_genes, function(g) {
  x <- fam[gene == g]
  if (!nrow(x)) return(data.table(lncRNA = g, cluster = "not significant in any cluster"))
  x[, first_top_N_capturing := vapply(seq_len(.N), function(i) { ok <- topn_sweep[vapply(topn_sweep, function(N)
      nrow(unique_at(N)[cluster == x$cluster[i] & gene == g]) > 0, TRUE)]; if (length(ok)) as.integer(ok[1]) else NA_integer_ }, 1L)]
  x[, .(lncRNA = g, cluster, pct.1, pct.2, avg_log2FC = round(avg_log2FC, 3), rank_pct1, rank_logFC, first_top_N_capturing)]
}), fill = TRUE)
lnc_clusters <- union(unique(lnc_sig$cluster), ct_spec[family == "SMC", cluster])   # every SMC cluster gets the lncRNA box

## ---- ct-tables
## Table 1 (sheet 1) and Table 2 (sheet 2); the genes of every dot plot (one row per gene)
called <- merge(S, ct_spec[, .(cluster, cell_type = list)], by = c("cluster", "cell_type"))
setorder(called, cluster, order_in_cluster)
fmt_u <- function(d) if (!nrow(d)) "none (no significant FindAllMarkers gene unique to this cluster)" else
  paste(d$gene, collapse = ", ")
table1 <- rbindlist(lapply(lv_abc, function(k) data.table(
  Cluster = k,
  `Selected Canonical markers in each cluster from predefined list of canonical markers for plotting` =
    paste(called[cluster == k, gene], collapse = ", "),
  `Specifically expressed genes in each cluster among the top-N genes, ranked pct.1 (FindAllMarkers)` = fmt_u(uniq[cluster == k]),
  `Selected Specifically expressed genes in each cluster among the top-N genes, ranked pct.1 (FindAllMarkers) for plotting` =
    { u <- uniq_plot[cluster == k, gene]; if (length(u)) paste(u, collapse = ", ") else "none" },
  `lncRNA probes plotted` = if (k %in% lnc_clusters) paste(lnc_genes, collapse = ", ") else "none")))
setnames(table1, 3:4, sub("top-N", paste0("top-", top_n_unique), names(table1)[3:4]))
table2 <- ct_spec[order(cluster), .(Cluster = cluster, `Cell type` = code, `Cell type (full name)` = full,
                                    `Cell State` = state)]
genes_plot <- rbindlist(list(
  called[, .(cluster, cell_type = lab_code[cluster], gene, block = "canonical", position = order_in_cluster)],
  uniq_plot[, .(cell_type = lab_code[cluster], gene, block = "unique", position = seq_len(.N)), by = cluster][, .(cluster, cell_type, gene, block, position)],
  rbindlist(lapply(lnc_clusters, function(k) data.table(cluster = k, cell_type = lab_code[k], gene = lnc_genes, block = "lncRNA",
                                                       position = seq_along(lnc_genes))))))
setorder(genes_plot, cluster, block, position)
fwrite(table1, file.path(ct_dir, "Table1_genes_per_cluster.csv"))
fwrite(table2, file.path(ct_dir, "Table2_cell_types.csv"))
fwrite(step_reading, file.path(ct_dir, "StepA_markers_expressed_per_list_and_cluster.csv"))
fwrite(sweep, file.path(ct_dir, "TopN_sweep_unique_genes.csv"))
fwrite(lnc_table, file.path(ct_dir, "lncRNA_table.csv"))
fwrite(genes_plot, file.path(ct_dir, "Genes_to_plot.csv"))
fwrite(ev_list, file.path(ct_dir, "Naming_evidence_per_list_and_cluster.csv"))
fwrite(ct_check, file.path(ct_dir, "Check_names_against_evidence.csv"))
fwrite(rule_tab, file.path(ct_dir, "Rule_calibrated_on_selection_by_eye.csv"))
fwrite(rule_check, file.path(ct_dir, "Rule_check_against_selection_by_eye.csv"))
fwrite(ct_hand, file.path(ct_dir, "Markers_selected_by_eye.csv"))

## ---- ct-plot-helpers
## dot plot with boxes of genes (one box per block); rows = clusters; values as in the run's dot plots
## (canonical genes: the dot-plot values; unique genes and lncRNAs: mean log expression, scaled across clusters)
dot_values <- function(genes, block_of, list_of = NULL) {
  d <- rbindlist(lapply(seq_along(genes), function(i) {
    g <- genes[i]; ct <- if (!is.null(list_of)) list_of[i] else NA_character_
    v <- if (!is.na(ct)) V[cell_type == ct & gene == g, .(cluster, z, pct)] else NULL
    if (is.null(v) || !nrow(v)) v <- merge(ml[gene == g, .(cluster, z = pmax(pmin(zl, 2.5), -2.5))],
                                           pt[gene == g, .(cluster, pct = 100 * frac)], by = "cluster")
    if (!nrow(v)) return(NULL)
    v[, `:=`(gene = g, slot = i, block = block_of[i])]
  }))
  d
}
save_dot <- function(d, rows_lab, ttl, sub, f, cap, lnc_block = "lncRNAs", row_order = lv_abc) {
  if (is.null(d) || !nrow(d)) return(invisible(NULL))
  d <- copy(d); d[, block := factor(block, levels = unique(block))]
  d[, xid := factor(paste(slot, gene), levels = unique(paste(slot, gene)[order(slot)]))]
  d[, row := factor(rows_lab[cluster], levels = rows_lab[row_order])]
  d[, size := pmin(pct, cap)]
  lab_x <- setNames(sub("^[0-9]+ ", "", levels(d$xid)), levels(d$xid))
  p <- ggplot(d, aes(xid, row)) + geom_point(aes(size = size, colour = pmax(pmin(z, 2.5), -2.5))) +
    facet_grid(. ~ block, scales = "free_x", space = "free_x") +
    scale_colour_gradientn(colours = dot_cols, limits = c(-2.5, 2.5), name = "Average expression\n(scaled z, per gene)") +
    scale_size_area(max_size = 6, limits = c(0, cap), breaks = cap * c(0.25, 0.5, 0.75, 1),
                    name = paste0("Percent expressed\n(>= ", cap, "% = max size)")) +
    scale_x_discrete(labels = lab_x) + labs(x = NULL, y = NULL, title = ttl, subtitle = sub) +
    theme_bw(base_size = 11) +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, face = "bold", size = 8),
          axis.text.y = element_text(face = "bold"), strip.text = element_text(face = "bold", size = 8),
          plot.title = element_text(face = "bold", size = 11), panel.grid = element_blank(),
          panel.spacing.x = unit(0.25, "lines"))
  if (lnc_block %in% d$block)                                                  # the dashed line before the lncRNA probes
    p <- p + geom_vline(data = data.frame(block = factor(lnc_block, levels = levels(d$block))), aes(xintercept = 0.45),
                        linetype = "dashed", linewidth = 0.6)
  n_g <- uniqueN(d$xid); w <- max(8, 0.24 * n_g + 0.13 * max(nchar(rows_lab)) + 4.5); h <- max(4.5, 0.42 * length(lv_abc) + 3.2)
  dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
  ggsave(f, p, width = min(w, 49), height = h, dpi = dpi, device = "tiff", compression = "lzw", bg = "white", limitsize = FALSE)
  invisible(f)
}
heat_genes <- function(genes, block_of, rows_lab, ttl, f) {
  keep <- !duplicated(genes); genes <- genes[keep]; block_of <- block_of[keep]
  m <- ml[gene %in% genes, .(gene, cluster, z = pmax(pmin(zl, 2.5), -2.5))]
  if (!nrow(m)) return(invisible(NULL))
  m[, gene := factor(gene, levels = rev(genes))][, col := factor(rows_lab[cluster], levels = rows_lab[order_rows])]
  m[, block := factor(block_of[match(as.character(gene), genes)], levels = unique(block_of))]
  p <- ggplot(m, aes(col, gene, fill = z)) + geom_tile(colour = "white", linewidth = 0.2) +
    facet_grid(block ~ ., scales = "free_y", space = "free_y") +
    scale_fill_gradient2(low = dot_cols[1], mid = "white", high = dot_cols[3], midpoint = 0, limits = c(-2.5, 2.5), name = "z-score") +
    scale_x_discrete(position = "top") + labs(x = NULL, y = NULL, title = ttl) + theme_minimal(base_size = 10) +
    theme(axis.text.x = element_text(face = "bold", angle = 45, hjust = 0, vjust = 0), axis.text.y = element_text(face = "bold", size = 7),
          strip.text.y = element_blank(),                                   # the cluster names are on the top axis only
          plot.title = element_text(face = "bold", margin = margin(b = 8 + 3.9 * max(nchar(rows_lab)))),   # title above the names
          plot.margin = margin(10, 10 + 3.6 * max(nchar(rows_lab)), 10, 10), panel.grid = element_blank())
  dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
  ggsave(f, p, width = max(7, 0.5 * length(lv_abc) + 0.1 * max(nchar(rows_lab)) + 4),
         height = min(48, 0.15 * length(genes) + 3 + 0.075 * max(nchar(rows_lab))),
         dpi = dpi, device = "tiff", compression = "lzw", bg = "white", limitsize = FALSE)
}
map_lab <- function(d, cols, ttl, f, pt, equal = TRUE, names_on = TRUE) {
  set.seed(42); d <- d[sample(.N)]
  n_k <- d[, .N, by = lab]; lvl <- names(cols)[names(cols) %in% d$lab]
  p <- ggplot(d, aes(x, y, colour = factor(lab, levels = lvl))) + geom_point(size = pt, alpha = 0.8, stroke = 0, shape = 16) +
    scale_colour_manual(values = cols, labels = setNames(sprintf("%s  (n = %s)", n_k$lab, fmt(n_k$N)), n_k$lab)[lvl], name = NULL) +
    guides(colour = guide_legend(override.aes = list(size = 4, alpha = 1))) + labs(title = ttl, x = NULL, y = NULL) +
    theme_void(base_size = 13) + theme(plot.title = element_text(face = "bold"), legend.text = element_text(face = "bold"))
  if (names_on) { ctr <- d[, .(x = median(x), y = median(y)), by = lab]
    p <- p + geom_label(data = ctr, aes(x, y, label = lab), inherit.aes = FALSE, fontface = "bold", size = 4, fill = "white", alpha = 0.85) }
  if (equal) p <- p + coord_equal()
  dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
  ggsave(f, p, width = 11 + 0.09 * max(nchar(names(cols))), height = 10, dpi = dpi, device = "tiff", compression = "lzw", bg = "white")
}
map_grid_lab <- function(d, cols, ttl, f, equal = TRUE) {
  lvl <- names(cols)[names(cols) %in% d$lab]; bg <- d[sample(.N, min(.N, 20000))]
  d[, panel := factor(lab, levels = lvl)]; n_k <- d[, .N, by = lab]
  p <- ggplot(d, aes(x, y)) + geom_point(data = bg[, .(x, y)], colour = "grey88", size = 0.15, shape = 16) +
    geom_point(aes(colour = panel), size = 0.3, shape = 16) + facet_wrap(~ panel) +
    scale_colour_manual(values = cols, labels = setNames(sprintf("%s  (n = %s)", n_k$lab, fmt(n_k$N)), n_k$lab)[lvl], name = NULL) +
    guides(colour = guide_legend(override.aes = list(size = 4, alpha = 1))) + labs(title = ttl) + theme_void(base_size = 12) +
    theme(plot.title = element_text(face = "bold"), strip.text = element_blank(),   # the names are in the legend only
          legend.text = element_text(face = "bold"))
  if (equal) p <- p + coord_equal()
  ggsave(f, p, width = 11 + 0.09 * max(nchar(names(cols))), height = 10, dpi = dpi, device = "tiff", compression = "lzw", bg = "white")
}

## ---- ct-plots-reading
## 1. each list: the markers expressed in each cluster, arranged (one box per cluster; rows a-h)
for (i in seq_along(ct_types)) {
  ct <- ct_types[i]; x <- S[cell_type == ct]; if (!nrow(x)) next
  x <- x[order(match(cluster, lv_abc), order_in_cluster)]
  d <- dot_values(x$gene, paste("cluster", x$cluster), rep(ct, nrow(x)))
  save_dot(d, setNames(lv_abc, lv_abc), paste0(ct, ": markers expressed in each cluster, largest and reddest first"),
           paste0(unique(x$selected_by), " | one box per cluster | dot size classes >= 18, 13.5, 9, 4.5 %, reddest first within each"),
           file.path(ct_dir, "01_markers_expressed_per_list", sprintf("%02d_%s.tiff", i, safe_name(ct))), ct_cap_read)
}
## 2. each cluster: the expressed markers of every list together (one box per list; rows a-h)
for (k in lv_abc) {
  x <- S[cluster == k][order(match(cell_type, ct_types), order_in_cluster)]; if (!nrow(x)) next
  d <- dot_values(x$gene, x$cell_type, x$cell_type)
  save_dot(d, setNames(lv_abc, lv_abc), paste0("Cluster ", k, ": markers expressed, every list"),
           "one box per list; within each box largest dots first, reddest first",
           file.path(ct_dir, "02_markers_expressed_per_cluster", paste0("cluster_", k, ".tiff")), ct_cap_read)
}
## 3. each cluster: the markers of the list that names it, then its unique genes and the lncRNA probes (rows a-h)
cluster_genes <- function(k) {
  cn <- called[cluster == k]; u <- uniq_plot[cluster == k, gene]
  g <- c(cn$gene, u, if (k %in% lnc_clusters) lnc_genes)
  b <- c(rep(paste0("Canonical: ", ct_spec[cluster == k, list]), nrow(cn)), rep(paste0("Unique (top ", top_n_unique, ", pct.1)"), length(u)),
         if (k %in% lnc_clusters) rep("lncRNAs", length(lnc_genes)))
  l <- c(rep(ct_spec[cluster == k, list], nrow(cn)), rep(NA_character_, length(g) - nrow(cn)))
  list(g = g, b = b, l = l)
}
for (k in ct_spec$cluster) {
  x <- cluster_genes(k); d <- dot_values(x$g, x$b, x$l)
  save_dot(d, setNames(lv_abc, lv_abc), paste0("Cluster ", k, " = ", lab_state[k]),
           paste0(ct_spec[cluster == k, full], " | canonical markers largest and reddest first | unique genes ranked pct.1"),
           file.path(ct_dir, "03_cluster_called", sprintf("%s_%s.tiff", k, safe_name(lab_code[k]))), ct_cap_read)
}

## ---- ct-plots-labelled
## 4. maps, heatmaps and dot plots labelled by cell type (the Cell type of Table 2) and by cell subtype (the Cell State of Table 2)
## labelled by cell type: the Cell type of Table 2 (SMC1, EC1, ...); labelled by cell subtype: the Cell State of Table 2;
## the colours are the same in both (one colour per cluster, sub_cols)
labels_sets <- list(
  labelled_by_cell_type    = list(lab = lab_code, cols = setNames(sub_cols[ct_spec$code], ct_spec$code)),
  labelled_by_cell_subtype = list(lab = setNames(ct_spec$state, ct_spec$cluster),
                                  cols = setNames(sub_cols[ct_spec$code], ct_spec$state)))
fp_f <- file.path(n_dir, "01_flightpath", "flightpath_cell_coords.csv")
fp <- if (file.exists(fp_f)) fread(fp_f, select = c("cell_id", "x", "y")) else NULL
ul_f <- list.files(n_dir, "^UMAP_InSituType_logliks_coords.*\\.csv$", full.names = TRUE)[1]
ul <- if (!is.na(ul_f)) fread(ul_f)[, .(cell_id, x = UMAP_1, y = UMAP_2)] else NULL
order_rows <- ct_spec$cluster
unlink(file.path(ct_dir, names(labels_sets)), recursive = TRUE)   # the labelled plots are redrawn from scratch: none of an earlier run is left
for (nm in names(labels_sets)) {
  L <- labels_sets[[nm]]; od <- file.path(ct_dir, nm)
  cc_l <- cc_all[, .(cell_id, section, cluster, lab = L$lab[cluster])]
  views <- list(Flightpath = fp, UMAP_InSituType_logliks = ul, Tissue_xy = cc_all[, .(cell_id, x = x_plot, y = y_plot)])
  for (v in names(views)) { if (is.null(views[[v]])) next
    d <- merge(views[[v]], cc_l, by = "cell_id")
    map_lab(d, L$cols, paste0(study, ": ", gsub("_", " ", v), ", ", gsub("_", " ", nm)), file.path(od, v, paste0("A_all_", v, ".tiff")),
            pt = 0.6, equal = v != "UMAP_InSituType_logliks", names_on = FALSE)
    map_grid_lab(d, L$cols, paste0(study, ": ", gsub("_", " ", v), ", one panel per label"), file.path(od, v, paste0("B_grid_", v, ".tiff")),
                 equal = v != "UMAP_InSituType_logliks")
  }
  for (s in sort(unique(cc_l$section))) {
    d <- merge(cc_all[section == s, .(cell_id, x = x_plot, y = y_plot)], cc_l, by = "cell_id")
    map_lab(d, L$cols, paste0(study, ": section ", s, ", ", gsub("_", " ", nm)), file.path(od, "Tissue_xy", "per_section", paste0(safe_name(s), ".tiff")),
            pt = 1.5, names_on = FALSE)
  }
  rows_lab <- if (nm == "labelled_by_cell_type") setNames(ct_spec$code, ct_spec$cluster) else
    setNames(ct_spec$state, ct_spec$cluster)
  rows_lab <- rows_lab[lv_abc]
  can_g <- unlist(lapply(order_rows, function(k) called[cluster == k, gene])); can_b <- unlist(lapply(order_rows, function(k) rep(rows_lab[k], nrow(called[cluster == k]))))
  heat_genes(can_g, can_b, rows_lab, paste0(study, ": canonical markers of each cluster"), file.path(od, "heatmaps", "Heatmap_canonical_only.tiff"))
  un_g <- uniq_plot[order(match(cluster, order_rows)), gene]
  un_b <- uniq_plot[order(match(cluster, order_rows)), paste0(rows_lab[cluster], ": unique")]
  heat_genes(c(can_g, un_g), c(can_b, un_b), rows_lab, paste0(study, ": canonical markers, then unique genes of each cluster"),
             file.path(od, "heatmaps", "Heatmap_canonical_then_unique.tiff"))
  for (cap in caps_ct) {
    for (k in order_rows) { x <- cluster_genes(k); d <- dot_values(x$g, x$b, x$l)
      save_dot(d, rows_lab, rows_lab[k], paste0(ct_spec[cluster == k, full], " (cluster ", k, ") | cap ", cap, "%"),
               file.path(od, paste0("dotplot_", cap, "pct"), "01_per_cluster", sprintf("%02d_%s.tiff", match(k, order_rows), safe_name(lab_code[k]))), cap,
               row_order = rev(order_rows)) }
    g_all <- unlist(lapply(order_rows, function(k) called[cluster == k, gene])); b_all <- unlist(lapply(order_rows, function(k) rep(lab_code[k], nrow(called[cluster == k]))))
    l_all <- unlist(lapply(order_rows, function(k) called[cluster == k, cell_type]))
    save_dot(dot_values(g_all, b_all, l_all), rows_lab, paste0(study, ": canonical markers of every cluster"), paste0("cap ", cap, "%"),
             file.path(od, paste0("dotplot_", cap, "pct"), "02_all_canonical.tiff"), cap, row_order = rev(order_rows))
    u2 <- uniq_plot[order(match(cluster, order_rows))]
    g2 <- c(g_all, u2$gene, lnc_genes); b2 <- c(b_all, paste0(lab_code[u2$cluster], " unique"), rep("lncRNAs", length(lnc_genes)))
    save_dot(dot_values(g2, b2, c(l_all, rep(NA_character_, length(g2) - length(l_all)))), rows_lab,
             paste0(study, ": canonical markers, unique genes and lncRNAs of every cluster"), paste0("cap ", cap, "%"),
             file.path(od, paste0("dotplot_", cap, "pct"), "03_all_canonical_then_unique.tiff"), cap, row_order = rev(order_rows))
  }
  fwrite(data.table(label = names(L$cols), colour = L$cols), file.path(od, "colours_used.csv"))
  fwrite(cc_all[, .(cell_id, section, cluster, cell_type = lab_fam[cluster], cell_subtype = lab_code[cluster], cell_state = ct_spec$state[match(cluster, ct_spec$cluster)])],
         file.path(od, "cells_labelled.csv"))
}
## folder names with "%" (as in the run's own folders)
for (nm in names(labels_sets)) for (cap in caps_ct) {
  from <- file.path(ct_dir, nm, paste0("dotplot_", cap, "pct")); to <- file.path(ct_dir, nm, paste0("dotplot_", cap, "%"))
  if (dir.exists(to)) unlink(to, recursive = TRUE); if (dir.exists(from)) file.rename(from, to)
}

## ---- ct-workbook
wb <- createWorkbook(); hs <- createStyle(textDecoration = "bold", fgFill = "#DCE6F1", wrapText = TRUE)
sheets <- list(`1_Table1_genes` = table1, `2_Table2_cell_types` = table2, `3_StepA_reading` = step_reading,
               `4_Arranged_per_list` = arranged, `5_Naming_evidence` = ev_list, `6_Check_names` = ct_check,
               `7_TopN_sweep` = sweep, `8_Unique_genes` = uniq, `9_lncRNAs` = lnc_table, `10_Genes_to_plot` = genes_plot,
               `11_Selected_by_eye` = ct_hand, `12_Rule` = rule_tab, `13_Rule_check` = rule_check,
               `14_Settings` = data.table(setting = c("dot-plot values read", "dot-size classes (%)", "top-N sweep", "top N used",
                                                      "unique genes plotted", "lncRNA probes", "caps of the dot plots"),
                                          value = c(paste0("dotplot_", ct_cap_read, "%"), paste(size_breaks, collapse = ", "),
                                                    paste(topn_sweep, collapse = ", "), top_n_unique, n_unique_plot,
                                                    paste(lnc_genes, collapse = ", "), paste(caps_ct, collapse = ", "))))
for (s in names(sheets)) { addWorksheet(wb, s); writeData(wb, s, sheets[[s]], headerStyle = hs); freezePane(wb, s, firstRow = TRUE)
  setColWidths(wb, s, cols = seq_len(ncol(sheets[[s]])), widths = if (s %in% c("1_Table1_genes", "2_Table2_cell_types")) 45 else 16) }
for (i in seq_len(nrow(table2))) addStyle(wb, "2_Table2_cell_types", createStyle(fgFill = sub_cols[table2$`Cell type`[i]],
  fontColour = "white", textDecoration = "bold"), rows = i + 1, cols = 2)
saveWorkbook(wb, file.path(ct_dir, paste0("Final_celltyping_", study, "_", qc_tag, ".xlsx")), overwrite = TRUE)
message("Cell typing done: ", nrow(ct_spec), " clusters named; results in ", ct_dir)
print(table2[, 1:4])

## =============================================================================
## END
## =============================================================================
message("\nRESULTS FOLDER:  ", res_dir, "\nCHOSEN RUN:      ", n_dir, "  (", n_used, " clusters)",
        "\nR TABLES/PLOTS:  ", r_out, "\nCELL TYPING:     ", ct_dir)
