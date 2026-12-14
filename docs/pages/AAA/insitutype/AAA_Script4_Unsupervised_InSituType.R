## =============================================================================
## AAA_Script4_Unsupervised_InSituType.R - results of the unsupervised InSituType clustering
## Lives in: /Users/maryamuhabilausman/Desktop/Cosmx_analysis/Unsupervised_clustering_latest/AAA/AAA_Script4_Unsupervised_InSituType.R
## =============================================================================
## All R code of the workbook page "Unsupervised clustering with InSituType" (04_unsupervised_insitutype.qmd), plus the
## cell-type score and marker heatmaps, which are kept here but not shown on the page.
## The clustering itself was run in the Terminal by the Python script
##   /Users/maryamuhabilausman/Desktop/Cosmx_analysis/Unsupervised_clustering_latest/terminal/unsupervised_insitutype_AAA_200counts_allgenes.py
## This script STARTS that clustering on the QC-filtered object (replacing results made from any other input),
## then prints the tables of the page and writes its maps, heatmaps and tables to N<n>/09_R_simplified_heatmaps_and_tables/.
## Last, the CELL TYPING names the clusters (canonical markers expressed in each cluster + unique FindAllMarkers genes)
## and writes tables, labelled plots and the Excel workbook to <results folder>/Celltyping_Results/ (replaced at every run).
## Run this script first (it takes hours), then render the page.
## Input: seurat_QC_filtered_removed_QC03_04_05_06_07_08_09_200counts.RDS, written by the Quality control page (flagged cells removed).
## Methods: Danaher P et al. (2022) Insitutype: likelihood-based cell typing for single cell spatial
##   transcriptomics. bioRxiv doi:10.1101/2022.10.19.512902; https://github.com/Nanostring-Biostats/InSituType
## RUN: step by step (Cmd+Enter), or  source("AAA_Script4_Unsupervised_InSituType.R", echo = TRUE)
## =============================================================================

## ---- setup
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(yaml) })

## ---- input, results folder and scripts
study      <- "AAA"
qc_tag     <- "QC03_04_05_06_07_08_09_200counts"                                # QC combination (Quality control page)
script_dir <- "/Users/maryamuhabilausman/Desktop/Cosmx_analysis/Unsupervised_clustering_latest/AAA"   # <- change here: folder holding config_AAA.yaml
cfg        <- read_yaml(file.path(script_dir, "config_AAA.yaml"), fileEncoding = "UTF-8")
qc_dir     <- file.path(cfg$paths$qc_counts_dir, qc_tag)                                   # written by the Quality control page
in_file    <- file.path(qc_dir, paste0("seurat_QC_filtered_removed_", qc_tag, ".RDS"))     # INPUT: QC-filtered cells
res_dir    <- file.path(qc_dir, "InSituType_unsupervised_allgenes")                        # results of the clustering
py_file    <- "/Users/maryamuhabilausman/Desktop/Cosmx_analysis/Unsupervised_clustering_latest/terminal/unsupervised_insitutype_AAA_200counts_allgenes.py"   # <- change here: the clustering script
## the finished run that is named here. Given: the clustering is NOT started and nothing in its folder is deleted; its folder
## (the folder holding N14) is used as the results folder. "" = the run made by this script in res_dir.
n_dir_use  <- "/Volumes/Untitled 2/Celltyping_Dec/AAA/QC03_04_05_06_07_08_09_200counts/Results/N14"   # <- change here
if (nzchar(n_dir_use)) res_dir <- dirname(n_dir_use)
caps_shown <- c(12, 18)                                # dot-plot caps (%) shown on this page
dpi        <- 300
fmt        <- function(n) format(n, big.mark = ",", scientific = FALSE, trim = TRUE)
safe_name  <- function(x) gsub("[^A-Za-z0-9]+", "_", x)       # as in the Python script

## =============================================================================
## RUN THE CLUSTERING (this script only; the workbook page reads the results)
## =============================================================================
force_rerun <- FALSE    # <- TRUE: empty the results folder and run the clustering again, even if it is finished
python_bin  <- ""       # <- leave "" to search; or give the Python that has the packages, e.g. "/opt/anaconda3/bin/python3"

if (!nzchar(n_dir_use)) {                    # a finished run is named (n_dir_use): no clustering is started, nothing is deleted
stopifnot("input object not found - run the Quality control page (QC-filtered object) first" = file.exists(in_file),
          "clustering script not found - check py_file" = file.exists(py_file))
message("input:   ", in_file)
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

## replace results made from another input; skip a finished run made from this input
stamp_file <- file.path(res_dir, "RUN_INPUT.txt")
done_file  <- file.path(res_dir, "RUN_COMPLETE.txt")
in_info    <- file.info(in_file)
stamp_now  <- c(normalizePath(in_file), format(in_info$size, scientific = FALSE), format(in_info$mtime, "%Y-%m-%d %H:%M:%S"))
same_input <- file.exists(stamp_file) && identical(readLines(stamp_file), stamp_now)
if (dir.exists(res_dir) && (force_rerun || !same_input)) {
  message(if (force_rerun) "force_rerun = TRUE" else "the results folder was not made from this input object",
          ": its contents are removed and the clustering is run again")
  unlink(res_dir, recursive = TRUE)
}
if (same_input && file.exists(done_file) && !force_rerun) {
  message("the clustering of this input object is already finished (", readLines(done_file)[1], ") - not run again")
} else {
  dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(stamp_now, stamp_file)
  unlink(done_file)
  log_file <- file.path(res_dir, "run_log.txt")
  args <- c(shQuote(py_file), "--input", shQuote(paste0(study, "=", normalizePath(in_file))),
            "--output", shQuote(res_dir), "--rscript", shQuote(file.path(R.home("bin"), "Rscript")))
  message("starting the clustering (this takes hours; messages also go to ", log_file, ") ...")
  cmd <- paste(shQuote(python_bin), "-u", paste(args, collapse = " "), "2>&1 | tee -a", shQuote(log_file),
               "; exit ${PIPESTATUS[0]}")
  status <- system2("bash", c("-c", shQuote(cmd)))
  if (!identical(as.integer(status), 0L) || !file.exists(file.path(res_dir, "00_choose_n_evidence", "chosen_n_report.txt")))
    stop("the clustering stopped with an error - see the messages above or ", log_file,
         ". Start this script again to resume.")
  writeLines(c(format(Sys.time(), "%Y-%m-%d %H:%M"), in_file), done_file)
  message("clustering finished")
}
} else message("naming the finished run ", n_dir_use, " (the clustering is not run again)")

## ---- results
ev_dir <- file.path(res_dir, "00_choose_n_evidence")
if (nzchar(n_dir_use)) {                                       # the finished run given at the top
  stopifnot("n_dir_use not found" = dir.exists(n_dir_use))
  n_dir  <- n_dir_use
  n_used <- as.integer(sub("^N", "", basename(n_dir)))
} else {
  stopifnot("no finished clustering in res_dir - run the R script AAA_Script4_Unsupervised_InSituType.R first" =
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
used_file <- file.path(res_dir, "_export_from_rds", study, "canonical_markers.csv")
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

## =============================================================================
## CELL TYPING - canonical markers expressed in each cluster + unique FindAllMarkers genes
## =============================================================================
## A. For each of the 17 cell types, the canonical markers expressed in each cluster are read from the run's own
##    dot-plot values (dotplot_18%/NN_<cell type>_values.csv) and ranked from highest to lowest expression.
## B. All markers expressed in a cluster, from all 17 lists, are put side by side (one dot plot per cluster) and
##    counted per list; the cluster is named after the list whose markers are expressed most, and most specifically.
## C. Unique genes: FindAllMarkers_significant.csv ranked by pct.1 within each cluster; a gene is unique to a
##    cluster when it is among that cluster's top N and among no other cluster's top N.
## D. Table 1 (markers), Table 2 (names), plots labelled by cell type and by cell state, Excel workbook.
## Everything goes to <results folder>/Celltyping_Results/, which is emptied first (00_cache is kept).

## ---- ct-settings
run_name      <- paste0(study, "_", qc_tag)                     # name of the cell-typing workbook
ct_dir        <- file.path(res_dir, "Celltyping_Results")     # results of the cell typing (replaced at every run)
ct_cap_read   <- 18      # dot-plot values the markers are read from (z and % expressed are the same at every cap)
z_min         <- 0.5     # "red": scaled average expression at least 0.5 (z, across clusters); markers are expressed at lower levels in this tissue (as in Control)
pct_min       <- 3       # "a visible dot": detected in at least 3% of the cluster's cells (smaller dots, as in Control)
top_n_unique  <- 100     # unique genes: the top N genes of each cluster ranked by pct.1, kept if in no other cluster's top N
n_unique_plot <- 20      # unique genes shown in the dot plots: the first 20 by pct.1
caps_ct       <- c(10, 12, 15, 18)                              # dot-plot caps (%) of the labelled dot plots
lnc_genes     <- c("LINC02398", "AC005332.9", "AC024901.1-1", "AC024901.1-2", "AC024901.1-3")   # lncRNAs of interest

## the names given to the clusters (decided from the evidence of chunks ct-read to ct-evidence; see the page).
## Rows are in the order used in the legends and plots. marker_list = the canonical list that names the cluster
## ("" when no list does); basis = the genes the cell state rests on. n_expected = the cells of the cluster in the run that was
## named (Results/N14): the script stops if a cluster of the run has another size, so that a name can never go to another
## cluster. The code is the label of the plots by cell type. matched_state = the name under which the cluster is compared
## with Control and TAA in the differential expression (Control canonical contractile SMCs = Contractile SMCs, Control
## activated remodeling SMCs = Synthetic SMCs, Control adventitial-like fibroblasts = Adventitial fibroblasts).
ct_spec <- fread(sep = "|", quote = "", colClasses = c(n_expected = "integer"), text = "
cluster|cell_type|code|cell_state|marker_list|basis|matched_state|n_expected
i|Smooth muscle cells|Smooth muscle cells 1|Contractile SMCs|Smooth muscle|SLC25A4, CAP2, ITGA8, ITGB1, PDGFA, LMO7 and VCL are reddest here, with CACNA1C and NDUFA4L2, contractile and mural genes; no significant FindAllMarkers gene|Contractile SMCs|280
l|Smooth muscle cells|Smooth muscle cells 2|Synthetic SMCs|Smooth muscle|PDE1A, RAMP1, HEY2, THRB, RCAN2, ST6GAL2 and MAP3K20 are reddest here; PDE1A and FHL2 lead its FindAllMarkers list (362 genes), which also holds ZEB2, FZD7, ACVR1 and STAT1, and CXCR2, CD28 and IL1R2, so some cells may be doublets with immune cells; RAMP1 is shared with the Control activated remodeling SMCs|Synthetic SMCs|1962
e|Pericytes|Pericytes 1|Transitional mural cells|Pericyte|CCL19, AVPR1A, TAGLN, ACTG2 and COL4A1 are reddest here; TAGLN, ACTG2 and COL4A1 are shared with the smooth muscle list, and the core pericyte genes KCNJ8, HIGD1B and COX4I2 are not highest here, so these are mural cells between pericytes and SMCs; no significant FindAllMarkers gene|Transitional mural cells|411
k|Pericytes|Pericytes 2|Pericytes|Pericyte|CSPG4 (the largest red dot of the pericyte list) and COX4I2 are reddest here; its FindAllMarkers list (1,089 genes) is led by mixed genes (RASA4, F2RL3, TPSAB1/2, APOE, HBA1/2, CLDN5, CFD), so neighbouring cells may contribute|Pericytes|5229
a|Fibroblasts|Fibroblasts 1|Matrix fibroblasts|Fibroblast|BOC, FBN1, MXRA8 and PTPN13 are reddest here, genes of matrix-producing fibroblasts; no significant FindAllMarkers gene|Matrix fibroblasts|377
b|Fibroblasts|Fibroblasts 2|Adventitial fibroblasts|Fibroblast|FBLN1, C1S, MFAP2, MMP2 and NNMT are reddest here, genes of complement-rich adventitial fibroblasts; its one FindAllMarkers gene (ADAM22) is also significant in h|Adventitial fibroblasts|645
d|Stromal cells|Stromal cells|Mesenchymal stromal cells||MED15, RASA4, AC024901.1-1, CXADR, KRT18, TWIST1, PTN, FZD1, FZD8, ZBTB16 and NR2F2 are among the genes of its FindAllMarkers list (564 genes); markers of many canonical lists are raised and none dominates, while the mesenchymal genes TWIST1, PTN and NR2F2 are among its markers, so it is named mesenchymal stromal cells; its programme (MED15, KRT18, CXADR, AC024901.1-1) is shared with the Control activated remodeling SMCs|Mesenchymal stromal cells|4919
m|Endothelial cells|Endothelial cells|Microvascular ECs|Endothelial|MMRN1, ERG, SOX17, PECAM1, CCL14, HEY1 and HEG1 are reddest here; no significant FindAllMarkers gene|Microvascular ECs|277
c|Macrophages|Macrophages|Inflammatory macrophages|Macrophage|FCGR1A/BP, IL10, NLRP3 and CTSS are reddest here; XCL1/2, RGS1, FCGR1A/BP and RGS2 are among its FindAllMarkers genes (509), and the NK genes XCL1/2 are also raised, so NK cells may be mixed in|Inflammatory macrophages|7705
j|Macrophages|Myeloid cells|Tissue-resident macrophages|Macrophage|PRKAG2, IRF5 and C1QA are reddest here, with ITGAM at a small dot, and dendritic-cell genes (FLT3, TLR10, LILRA4) also raised, so the cluster is labelled myeloid cells by cell type; no significant FindAllMarkers gene|Tissue-resident macrophages|258
g|Lymphocytes|Lymphocytes|Naive/memory lymphocytes|T cell|ITK, IL2RA, KAT2B, CD40LG, IL7R and TRAC are reddest here, with the naive/memory genes IL7R and CD40LG, and B-cell genes (CD19, CD79A, PAX5, BLK, CXCR5) equally raised, so T and B cells share this cluster; no significant FindAllMarkers gene|T and B lymphocytes|351
n|Plasma cells|Plasma cells|Plasma cells|Plasma cell|IGHG1/2, IGKC, IGLC1/2, IGHA1, XBP1 and JCHAIN are reddest here, and IGHG1/2, IGLL1, IGKC, IGHV1-69, IGLL5 and IGLC1/2 lead its FindAllMarkers list (168 genes)|Plasma cells|2455
f|Low-quality cells|Low-quality cells 1|Low-quality cells 1||only AIF1 is specific on any list; its 7 FindAllMarkers genes are led by the mitochondrial COX2 and COX1, with ICAM1, FGL2 and ATRX|Not compared (low quality)|2828
h|Low-quality cells|Low-quality cells 2|Low-quality cells 2||markers of no list dominate; its FindAllMarkers genes (197: PIAS1, SOX9, PDGFRA, BCHE, APOA1, MS4A2) come from unrelated cell types|Not compared (low quality)|3750
")

ct_spec[is.na(marker_list), marker_list := ""]
spec_order <- ct_spec$cluster

## ---- ct-check-spec
key_ct <- fread(file.path(n_dir, "cluster_key_and_counts.csv"))
key_ct[, cluster := as.character(cluster)]
if (!setequal(ct_spec$cluster, key_ct$cluster))
  stop("the clusters of this run (", paste(key_ct$cluster, collapse = " "), ") differ from those named in ct_spec (",
       paste(sort(ct_spec$cluster), collapse = " "), "). Name every cluster of this run in ct_spec.")
stopifnot("each cluster must have its own code" = !anyDuplicated(ct_spec$code),
          "each cluster must have its own cell state" = !anyDuplicated(ct_spec$cell_state),
          "each cluster needs a matched_state (its name across Control, TAA and AAA)" = all(!is.na(ct_spec$matched_state) & nzchar(ct_spec$matched_state)),
          "marker_list must be one of the 17 lists, or empty" = all(ct_spec$marker_list %in% c("", names(canonical_markers_17))))
ct_spec <- merge(ct_spec, key_ct[, .(cluster, n_cells, median_transcripts = if ("median_transcripts" %in% names(key_ct)) median_transcripts else NA_real_)],
                 by = "cluster")[match(spec_order, cluster)]
bad_n <- ct_spec[n_cells != n_expected]
if (nrow(bad_n))
  stop("the clusters of this run have other sizes than the clusters that were named (", paste(bad_n[, sprintf("%s: %s cells, named with %s", cluster, n_cells, n_expected)], collapse = "; "),
       "): this is another clustering, and the names of ct_spec do not belong to it. Check n_dir_use.")
lv_abc <- sort(ct_spec$cluster)                                  # clusters in alphabetical order (tables)

## ---- ct-read
## A. the canonical markers expressed in each cluster, list by list, read from the run's dot-plot values
read_dot_values <- function(cap) rbindlist(lapply(seq_along(canonical_markers_17), function(i) {
  ct <- names(canonical_markers_17)[i]
  f  <- file.path(n_dir, paste0("dotplot_", cap, "%"), sprintf("%02d_%s_values.csv", i, safe_name(ct)))
  if (!file.exists(f)) return(NULL)                              # no marker of this cell type on the panel
  d <- fread(f)
  data.table(cell_type = ct, gene = as.character(d$features.plot), cluster = as.character(d$id),
             z = round(d$avg.exp.scaled, 3), pct = round(d$pct.exp, 2))
}))
dv <- read_dot_values(ct_cap_read)
stopifnot("no dot-plot values found - check n_dir and ct_cap_read" = nrow(dv) > 0)
## the cluster where the gene is reddest, among the clusters where its dot is visible (a red dot too small to see
## does not count against a large red one; if no cluster reaches pct_min, all clusters are compared)
dv[, highest_in := { v <- pct >= pct_min; if (any(v)) cluster[v][which.max(z[v])] else cluster[which.max(z)] }, by = .(cell_type, gene)]
dv[, highest_here := highest_in == cluster]
on_lists <- unique(dv[, .(cell_type, gene)])[, n_lists := .N, by = gene]
dv[on_lists, on = .(cell_type, gene), list_specific := i.n_lists == 1]   # the gene is in this list only
## expressed = clearly red AND a visible dot; ranked from highest to lowest expression (z, then % expressed)
sel <- dv[z >= z_min & pct >= pct_min]
sel[, ct_order := match(cell_type, names(canonical_markers_17))]
setorder(sel, ct_order, cluster, -z, -pct)
sel[, rank_in_cluster := seq_len(.N), by = .(cell_type, cluster)]
n_on_panel <- dv[, .(n_on_panel = uniqueN(gene)), by = cell_type]   # markers of each list on the panel

## one table per cell type: the genes expressed in each cluster, highest first (bold = highest in this cluster)
expressed_table <- function(ct) {
  s <- sel[cell_type == ct]
  out <- data.table(cluster = lv_abc)
  g <- s[, .(n = .N, n_highest_here = sum(highest_here),
             genes = paste(ifelse(highest_here, paste0("**", gene, "**"), gene), collapse = ", ")), by = cluster]
  out <- merge(out, g, by = "cluster", all.x = TRUE)
  out[is.na(n), `:=`(n = 0L, n_highest_here = 0L, genes = "-")]
  out
}

## ---- ct-evidence
## B. per cluster and list: markers expressed, how many are highest in this cluster, how many of those are in this list only
tally <- sel[, .(n_expressed = .N, n_highest_here = sum(highest_here), n_list_specific_highest = sum(highest_here & list_specific),
                 mean_z = round(mean(z), 2), mean_pct = round(mean(pct), 1),
                 top_genes = paste(head(gene[highest_here], 8), collapse = ", ")), by = .(cluster, cell_type)]
tally <- merge(tally, n_on_panel, by = "cell_type")
tally[, pct_of_list := round(100 * n_expressed / n_on_panel)]
setorder(tally, cluster, -n_list_specific_highest, -n_highest_here, -n_expressed)
tally[, rank_list := seq_len(.N), by = cluster]
fam_n <- fread(file.path(n_dir, "05_findallmarkers", "FindAllMarkers_significant.csv"))[, .N, by = .(cluster = as.character(cluster))]
evidence <- merge(ct_spec[, .(cluster, code, cell_type, cell_state, marker_list, n_cells, median_transcripts)],
                  fam_n[, .(cluster, n_significant_FAM = N)], by = "cluster", all.x = TRUE)
evidence[is.na(n_significant_FAM), n_significant_FAM := 0L]
best <- tally[rank_list == 1, .(cluster, strongest_list = cell_type, strongest_n_highest = n_highest_here)]
second <- tally[rank_list == 2, .(cluster, second_list = cell_type, second_n_highest = n_highest_here)]
n_lists_hit <- tally[n_highest_here >= 2, .(n_lists_with_2plus_highest = .N), by = cluster]
evidence <- Reduce(function(x, y) merge(x, y, by = "cluster", all.x = TRUE), list(evidence, best, second, n_lists_hit))
evidence[is.na(n_lists_with_2plus_highest), n_lists_with_2plus_highest := 0L]
evidence[, named_after_strongest_list := ifelse(marker_list == "", NA, marker_list == strongest_list)]
setorder(evidence, cluster)

## the reasoning for one cluster, written out from the numbers above
because_text <- function(k) {
  e <- evidence[cluster == k]; s <- ct_spec[cluster == k]; t <- tally[cluster == k]
  head_txt <- sprintf("**Cluster %s** (%s cells%s; %s significant FindAllMarkers genes).", k, fmt(e$n_cells),
                      if (!is.na(e$median_transcripts)) paste0(", median ", fmt(e$median_transcripts), " transcripts") else "",
                      fmt(e$n_significant_FAM))
  ln <- function(r) sprintf("%s: %d of %d markers expressed, %d highest in %s%s", r$cell_type, r$n_expressed, r$n_on_panel,
                            r$n_highest_here, k, if (nzchar(r$top_genes)) paste0(" (", r$top_genes, ")") else "")
  if (s$marker_list != "") {
    r1 <- t[cell_type == s$marker_list]
    main <- if (nrow(r1)) ln(r1) else sprintf("%s: no marker passes the threshold here", s$marker_list)
    oth  <- head(t[cell_type != s$marker_list], 2)
    oth_txt <- if (nrow(oth)) paste0(" Next lists: ", paste(vapply(seq_len(nrow(oth)), function(i) ln(oth[i]), ""), collapse = "; "), ".") else ""
    flag <- if (isFALSE(e$named_after_strongest_list))
      sprintf(" *The list with most list-specific markers highest here is %s; the name follows %s for the reason given next.*",
              e$strongest_list, s$marker_list) else ""
    paste0(head_txt, " ", main, ".", oth_txt, flag, " **Therefore: ", s$cell_type, " (", s$code, "), ", s$cell_state,
           "**, because ", s$basis, ".")
  } else {
    lists <- t[n_highest_here >= 1, cell_type]
    paste0(head_txt, " Markers highest here come from ", length(lists), " lists (", paste(head(lists, 8), collapse = ", "),
           if (length(lists) > 8) ", ..." else "", ") without one dominating. **Therefore: ", s$cell_type, " (", s$code, "), ",
           s$cell_state, "**: ", s$basis, ".")
  }
}

## ---- ct-unique
## C. unique genes from FindAllMarkers (Python run, test as Seurat::FindAllMarkers(only.pos = TRUE)):
##    1. FindAllMarkers_significant.csv = genes with p_val_adj < 0.05 and avg_log2FC >= 0.25 in a cluster vs all other cells
##    2. within each cluster, the genes are ranked by pct.1 (fraction of the cluster's cells detecting the gene),
##       ties broken by avg_log2FC
##    3. the top N of each cluster are kept (top_n_unique)
##    4. a gene is unique to a cluster when it is in that cluster's top N and in no other cluster's top N
fam <- fread(file.path(n_dir, "05_findallmarkers", "FindAllMarkers_significant.csv"))
fam[, cluster := as.character(cluster)]
setorderv(fam, c("cluster", "pct.1", "avg_log2FC"), c(1, -1, -1))
fam[, rank_pct1 := seq_len(.N), by = cluster]                      # 1 = detected in the largest share of the cluster's cells
top_fam <- fam[rank_pct1 <= top_n_unique]
top_fam[, n_clusters_in_top := uniqueN(cluster), by = gene]
uniq <- top_fam[n_clusters_in_top == 1]                            # in this cluster's top N only
uniq[, rank_unique := seq_len(.N), by = cluster]
unique_counts <- merge(data.table(cluster = lv_abc), uniq[, .(unique_genes = .N), by = cluster], by = "cluster", all.x = TRUE)
unique_counts[is.na(unique_genes), unique_genes := 0L]
unique_counts <- merge(unique_counts, fam_n[, .(cluster, significant_genes = N)], by = "cluster", all.x = TRUE)
unique_counts[is.na(significant_genes), significant_genes := 0L]
setcolorder(unique_counts, c("cluster", "significant_genes", "unique_genes"))
## genes plotted: the first n_unique_plot unique genes by pct.1 (the lncRNA probes get their own block)
uniq_plot <- uniq[!gene %in% lnc_genes][, .SD[seq_len(min(.N, n_unique_plot))], by = cluster]
## the lncRNA probes are plotted, all of them side by side, for every cluster in which at least one of them is a significant
## FindAllMarkers gene (whether or not it is among the cluster's unique genes)
lnc_sig      <- fam[gene %in% lnc_genes, .(gene, cluster)]
lnc_clusters <- intersect(lv_abc, unique(lnc_sig$cluster))       # clusters with at least one lncRNA probe significant

## ---- ct-table1
## D. Table 1: the genes of each cluster. plot_genes() gives the genes of each cluster's dot plot, and Table 1 is written from it,
##    so the plots show exactly the genes of Table 1 (columns 2, 4 and 5).
none_fam <- "none (no gene significant uniquely in this cluster)"
canon_of <- function(k) {                                          # canonical markers of the naming list that pass z_min and pct_min
  ml <- ct_spec[cluster == k, marker_list]
  if (ml == "") return(character(0))
  sel[cluster == k & cell_type == ml, gene]                        # highest to lowest expression
}
plot_genes <- function(k) {
  ml <- ct_spec[cluster == k, marker_list]
  cg <- canon_of(k); c_note <- ""
  if (!length(cg) && ml != "") {                                   # no marker of the naming list passes: its highest markers here
    cg <- head(dv[cluster == k & cell_type == ml & z > 0][order(-z, -pct), unique(gene)], 10)
    if (length(cg)) c_note <- "below threshold"
  }
  if (!length(cg) && ml == "") {                                   # no naming list: the markers of any list that are highest here
    cg <- head(unique(sel[cluster == k & highest_here == TRUE][order(-z, -pct), gene]), 10)
    if (length(cg)) c_note <- "any list"
  }
  ug <- uniq_plot[cluster == k, gene]; u_note <- ""
  if (!length(ug)) {                                               # no unique gene: the cluster's first FindAllMarkers genes by pct.1
    ug <- head(fam[cluster == k & !gene %in% lnc_genes, gene], n_unique_plot)
    if (length(ug)) u_note <- "shared"
  }
  list(canonical = cg, c_note = c_note, unique = ug, u_note = u_note,
       lnc = if (k %in% lnc_clusters) lnc_genes else character(0),
       lnc_sig = intersect(lnc_genes, lnc_sig[cluster == k, gene]))
}
pg_all <- setNames(lapply(lv_abc, plot_genes), lv_abc)
table1 <- rbindlist(lapply(lv_abc, function(k) {
  p <- pg_all[[k]]; ml <- ct_spec[cluster == k, marker_list]; ug_all <- uniq[cluster == k, gene]
  c_txt <- if (!length(p$canonical)) "none (no canonical marker is expressed in this cluster)" else switch(p$c_note,
    "below threshold" = paste0(paste(p$canonical, collapse = ", "), " (no ", ml, " marker passes z >= ", z_min, " and >= ", pct_min,
                               "% here; its markers with the highest z here are shown)"),
    "any list"        = paste0(paste(p$canonical, collapse = ", "), " (no list names this cluster; the markers of any list that are highest here are shown)"),
    paste(p$canonical, collapse = ", "))
  u_txt <- if (!length(p$unique)) "none (no significant FindAllMarkers gene)" else if (p$u_note == "shared")
    paste0(paste(p$unique, collapse = ", "), " (no unique gene; the cluster's first FindAllMarkers genes by pct.1, also in other clusters' top ",
           top_n_unique, ", are shown)") else paste(p$unique, collapse = ", ")
  l_txt <- if (!length(p$lnc)) "none (no lncRNA probe is significant in this cluster)" else
    paste0(paste(p$lnc, collapse = ", "), " (significant here: ", paste(p$lnc_sig, collapse = ", "), ")")
  data.table(Cluster = k,
             `Selected Canonical markers in each cluster from predefined list of canonical markers for plotting` = c_txt,
             `Specifically expressed genes in each cluster among the top-N genes, ranked pct.1 (FindAllMarkers)` =
               if (length(ug_all)) paste(ug_all, collapse = ", ") else none_fam,
             `Selected Specifically expressed genes in each cluster among the top-N genes, ranked pct.1 (FindAllMarkers) for plotting (top 20)` = u_txt,
             `lncRNA probes plotted` = l_txt)
}))
setnames(table1, 3:4, sub("top-N", paste0("top-", top_n_unique), names(table1)[3:4]))

## ---- ct-table2
table2 <- ct_spec[order(cluster), .(Cluster = cluster, `Cell type (full)` = cell_type, `Cell type (code)` = code, `Cell State` = cell_state,
                                    `Cell state (matched)` = matched_state)]   # matched: the same name in Control, TAA and AAA = the same state (used by the DE)

## ---- ct-name-check
## each name against its own evidence: the list that names a cluster should be the list with the most list-specific markers
## highest in it, and at least one of its markers should pass z_min and pct_min there. A cluster that fails is not wrong by
## itself (two states of one cell type share their list; a low-quality cluster has none), but its basis must say why.
name_check <- rbindlist(lapply(ct_spec$cluster, function(k) {
  s <- ct_spec[cluster == k]; e <- evidence[cluster == k]; r <- tally[cluster == k & cell_type == s$marker_list]
  status <- if (s$marker_list == "") "no list names this cluster" else if (!nrow(r))
    "CHECK: no marker of the naming list passes the threshold here" else if (r$n_highest_here == 0)
    "CHECK: none of the naming list's markers is highest in this cluster" else if (r$rank_list > 1)
    paste0("CHECK: the naming list ranks ", r$rank_list, " here; ", e$strongest_list, " ranks first") else "OK"
  data.table(cluster = k, code = s$code, cell_state = s$cell_state, named_after = ifelse(s$marker_list == "", "-", s$marker_list),
             markers_passing = if (nrow(r)) r$n_expressed else 0L, highest_here = if (nrow(r)) r$n_highest_here else 0L,
             strongest_list = e$strongest_list, status = status)
}))

## ---- ct-plots
## =============================================================================
## E. plots and Excel (this script only; the page shows the files). Celltyping_Results is emptied first (00_cache kept).
## =============================================================================
suppressPackageStartupMessages(library(openxlsx))
dir.create(ct_dir, recursive = TRUE, showWarnings = FALSE)
old <- setdiff(list.files(ct_dir, all.files = FALSE, no.. = TRUE), "00_cache")
unlink(file.path(ct_dir, old), recursive = TRUE)
message("Celltyping_Results emptied (00_cache kept): ", ct_dir)
dir.create(file.path(ct_dir, "00_cache"), showWarnings = FALSE)
dir.create(file.path(ct_dir, "checks"), showWarnings = FALSE)

ord   <- ct_spec$cluster                                           # plotting order (ct_spec rows)
col_f <- file.path(n_dir, "cluster_colours_used.csv")
cl_cols <- setNames(if (length(ord) <= 28) pal28[seq_along(sort(ord))] else grDevices::colorRampPalette(pal28)(length(ord)), sort(ord))
if (file.exists(col_f)) { x <- fread(col_f); if (all(c("cluster", "colour") %in% names(x))) cl_cols[as.character(x$cluster)] <- x$colour }
versions <- list(celltype  = list(dir = "labelled_by_cell_type",  name = "cell type (code)", lab = setNames(ct_spec$code, ord)),
                 cellstate = list(dir = "labelled_by_cell_state", name = "cell state",       lab = setNames(ct_spec$cell_state, ord)))
save_tiff <- function(p, f, w, h) {
  dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
  d <- min(dpi, floor(12000 / max(w, h)))                          # very wide plots: fewer dots per inch (max 12,000 pixels)
  ggsave(f, p, width = w, height = h, dpi = d, device = "tiff", compression = "lzw", bg = "white", limitsize = FALSE)
}
theme_map <- function() theme_void(base_size = 13) +
  theme(plot.title = element_text(face = "bold"), legend.title = element_text(face = "bold"), legend.text = element_text(face = "bold"),
        strip.text = element_text(face = "bold", size = 10), plot.background = element_rect(fill = "white", colour = NA))
pt_of <- function(n) if (n > 2e5) 0.3 else if (n > 5e4) 0.6 else 1.5

## ---- the coordinates of every cell: tissue, log-likelihood UMAP, flightpath
cells <- fread(file.path(n_dir, "cells_cluster.csv"))
cells[, cluster := as.character(cluster)]
sec_c <- intersect(c("section", "section_id"), names(cells))[1]
maps <- list(Tissue_xy = cells[, .(cell_id, x = x_plot, y = y_plot, cluster)])
if (!is.na(ll_file)) maps$UMAP_InSituType_logliks <- merge(fread(ll_file)[, .(cell_id, x = UMAP_1, y = UMAP_2)], cells[, .(cell_id, cluster)], by = "cell_id")
## flightpath: the run's own layout (same function and seed as the Python script), from insitutype_unsup_results.pkl
fp_cache <- file.path(ct_dir, "00_cache", "flightpath_cell_coords_from_run.csv")
pkl      <- file.path(n_dir, "insitutype_unsup_results.pkl")
fp_py <- c(
  "import sys, pickle, numpy as np, pandas as pd",
  "from sklearn.manifold import MDS",
  "pkl, cc_f, out, seed = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])",
  "d = pickle.load(open(pkl, 'rb')); res = d.get('res', d)",
  "probs = np.asarray(res['probs'], float); prof = np.asarray(res['profiles'], float); lv = np.asarray(res['lv']).astype(str)",
  "cc = pd.read_csv(cc_f, usecols=['cell_id', 'cluster'])",
  "if len(cc) != len(probs): sys.exit('cells_cluster.csv and the pkl hold different numbers of cells')",
  "agree = np.mean(lv[probs.argmax(1)] == cc.cluster.astype(str).values)",
  "if agree < 0.95: sys.exit(f'the pkl and cells_cluster.csv do not list the cells in the same order (agreement {agree:.2f})')",
  "K = probs.shape[1]; lp = np.log1p(np.maximum(prof, 0))",
  "cm = np.corrcoef(lp.T) if K > 1 else np.ones((1, 1)); dist = np.clip(1 - cm, 0, None); np.fill_diagonal(dist, 0)",
  "pos = MDS(n_components=2, dissimilarity='precomputed', random_state=seed, n_init=4).fit_transform(dist) if K > 2 else np.array([[0, 0], [1, 0]])[:K]",
  "pos = pos / (np.std(pos) + 1e-9); rng = np.random.default_rng(seed); conf = probs.max(1)",
  "cell = probs @ pos + rng.normal(0, 1, (len(probs), 2)) * (0.05 + 0.25 * (1 - conf))[:, None]",
  "pd.DataFrame(dict(cell_id=cc.cell_id, x=cell[:, 0], y=cell[:, 1])).to_csv(out, index=False)",
  "print('flightpath coordinates written:', out)")
if (file.exists(pkl) && (!file.exists(fp_cache) || file.mtime(fp_cache) < file.mtime(pkl))) {
  pyf <- tempfile(fileext = ".py"); writeLines(fp_py, pyf)
  st <- system2(python_bin, c(shQuote(pyf), shQuote(pkl), shQuote(file.path(n_dir, "cells_cluster.csv")), shQuote(fp_cache), "42"))
  if (!identical(as.integer(st), 0L)) message("flightpath coordinates could not be made (see the message above) - flightpath maps skipped")
}
if (file.exists(fp_cache)) maps <- c(list(Flightpath = merge(fread(fp_cache), cells[, .(cell_id, cluster)], by = "cell_id")), maps)

map_one <- function(d, cols, labs, title, f, equal, boxes = FALSE) {   # all clusters; names in the legend (and in boxes)
  set.seed(42); d <- d[sample(.N)]
  n_k <- d[, .N, by = lab]
  p <- ggplot(d, aes(x, y, colour = factor(lab, levels = labs))) +
    geom_point(size = pt_of(nrow(d)), alpha = 0.7, stroke = 0, shape = 16) +
    scale_colour_manual(values = cols, labels = sprintf("%s  (n = %s)", labs, fmt(n_k$N[match(labs, n_k$lab)])), name = NULL, drop = FALSE) +
    guides(colour = guide_legend(override.aes = list(size = 4, alpha = 1))) + labs(title = title) + theme_map()
  if (boxes) {                                                      # the name of each cluster in a box at its centre (median)
    ctr <- d[, .(x = median(x), y = median(y)), by = lab][, txt := vapply(lab, function(s) paste(strwrap(s, 22), collapse = "\n"), "")]
    p <- p + if (requireNamespace("ggrepel", quietly = TRUE))
      ggrepel::geom_label_repel(data = ctr, aes(x, y, label = txt), inherit.aes = FALSE, fontface = "bold", size = 4.2, colour = "black",
                                fill = "white", label.size = 0.3, min.segment.length = 0, box.padding = 0.6, seed = 42, max.overlaps = Inf) else
      geom_label(data = ctr, aes(x, y, label = txt), inherit.aes = FALSE, fontface = "bold", size = 4.2, colour = "black", fill = "white",
                 vjust = -0.4)
  }
  if (equal) p <- p + coord_equal()
  save_tiff(p, f, 13, 10)
}
map_grid <- function(d, cols, labs, title, f, equal) {            # one panel per cluster, other cells in grey
  n_k <- d[, .N, by = lab]
  pan <- setNames(sprintf("%s\n(n = %s)", labs, fmt(n_k$N[match(labs, n_k$lab)])), labs)
  set.seed(42); bg <- d[sample(.N, min(.N, 30000)), .(x, y)]
  bgs <- bg[rep(seq_len(.N), length(labs))][, panel := factor(rep(pan, each = nrow(bg)), levels = pan)]
  hl  <- copy(d)[, panel := factor(pan[lab], levels = pan)]
  nc  <- ceiling(sqrt(length(labs)))
  p <- ggplot(hl, aes(x, y)) + geom_point(data = bgs, colour = "grey88", size = 0.05, shape = 16) +
    geom_point(aes(colour = lab), size = max(0.2, pt_of(nrow(d)) * 0.8), alpha = 0.8, shape = 16) +
    facet_wrap(~ panel, ncol = nc) + scale_colour_manual(values = cols, guide = "none") + labs(title = title) + theme_map()
  if (equal) p <- p + coord_equal()
  save_tiff(p, f, 3.6 * nc + 1, 3.6 * ceiling(length(labs) / nc) + 1.2)
}

## ---- expression of every gene in every cluster (written by the Python run): mean log expression and % detected
read_gene_x_cluster <- function(f) {
  x <- fread(f); g <- as.character(x[[1]]); m <- as.matrix(x[, -1, with = FALSE]); rownames(m) <- g; m
}
mexp <- read_gene_x_cluster(file.path(n_dir, "05_findallmarkers", "mean_logexpr_gene_x_cluster.csv"))[, ord, drop = FALSE]
mpct <- read_gene_x_cluster(file.path(n_dir, "05_findallmarkers", "pct_expressing_gene_x_cluster.csv"))[, ord, drop = FALSE]
if (max(mpct, na.rm = TRUE) <= 1) mpct <- 100 * mpct                 # fractions -> %
zrow <- function(m) { z <- t(scale(t(m))); z[is.na(z)] <- 0; z }
mz   <- zrow(mexp)                                                  # scaled across clusters, per gene
dd_long <- data.table(gene = rep(rownames(mexp), ncol(mexp)), cluster = rep(colnames(mexp), each = nrow(mexp)),
                      mean_logexpr = round(as.vector(mexp), 4), z = round(as.vector(mz), 3), pct = round(as.vector(mpct), 2))

## ---- check: the values that select the canonical markers (the run's dot-plot values, dv) and the values that draw the plots
##      (mean log expression per gene and cluster, mexp) must describe the same clusters. For each cluster, the z-scores of the
##      canonical genes are correlated between the two files; the column of mexp that agrees best with a cluster must be that cluster.
##      A disagreement means the cluster letters (or columns) of the two files do not match, and the names of ct_spec cannot be trusted.
dvz  <- dcast(unique(dv[, .(gene, cluster, z)], by = c("gene", "cluster")), gene ~ cluster, value.var = "z")
g_ok <- intersect(dvz$gene, rownames(mz))
values_agreement <- rbindlist(lapply(ord, function(k) {
  if (!k %in% names(dvz)) return(data.table(cluster = k, cor_same_cluster = NA_real_, best_matching_column = NA_character_, cor_best = NA_real_))
  a  <- dvz[match(g_ok, gene)][[k]]
  cs <- apply(mz[g_ok, , drop = FALSE], 2, function(b) suppressWarnings(cor(a, b, use = "complete.obs")))
  data.table(cluster = k, cor_same_cluster = round(cs[[k]], 3), best_matching_column = names(which.max(cs)), cor_best = round(max(cs, na.rm = TRUE), 3))
}))
values_agreement[, agrees := !is.na(best_matching_column) & best_matching_column == cluster]
fwrite(values_agreement, file.path(ct_dir, "checks", "values_agreement_python_vs_R.csv"))
if (!all(values_agreement$agrees))
  warning("the dot-plot values (dotplot_", ct_cap_read, "%) and mean_logexpr_gene_x_cluster.csv disagree for cluster(s) ",
          paste(values_agreement[agrees == FALSE, cluster], collapse = ", "), ": the cluster letters of the two files do not match, ",
          "so the names of ct_spec may not belong to the clusters of this run. See checks/values_agreement_python_vs_R.csv.",
          call. = FALSE, immediate. = TRUE)

## ---- genes of each dot plot: exactly those of Table 1 (plot_genes): canonical markers | FindAllMarkers unique genes | lncRNA probes
blk_name <- function(kind, note) switch(kind,
  canonical = switch(note, "below threshold" = "Canonical markers (below threshold)", "any list" = "Canonical markers (any list)", "Canonical markers"),
  unique    = if (note == "shared") "FindAllMarkers genes (shared)" else "FindAllMarkers unique genes",
  lnc       = "lncRNA probes",
  top       = "Genes highest here (no canonical or FindAllMarkers gene)")
layout_cluster <- function(k) {
  p <- pg_all[[k]]
  L <- rbindlist(list(if (length(p$canonical)) data.table(gene = p$canonical, kind = "canonical", block = blk_name("canonical", p$c_note)),
                      if (length(p$unique))    data.table(gene = p$unique,    kind = "unique",    block = blk_name("unique", p$u_note)),
                      if (length(p$lnc))       data.table(gene = p$lnc,       kind = "lnc",       block = blk_name("lnc", ""))), use.names = TRUE)
  if (!nrow(L)) {                                                   # nothing in Table 1: the genes most expressed in this cluster
    v <- mz[, k]; v <- v[mpct[names(v), k] >= pct_min]
    L <- data.table(gene = head(names(sort(v, decreasing = TRUE)), 10), kind = "top", block = blk_name("top", ""))
  }
  L[, `:=`(owner = k, on_panel = gene %in% rownames(mexp))][]
}
lays <- setNames(lapply(ord, layout_cluster), ord)
if (any(!rbindlist(lays)$on_panel))
  message("genes of Table 1 without expression values (not drawn): ", paste(unique(rbindlist(lays)[on_panel == FALSE, gene]), collapse = ", "))

## one dot plot, one box (facet) per block of genes: the block names are strips above their genes. The size of the image is
## measured on the built plot (gene names, box names, row names, legend and titles), so nothing is cut off on any side.
gg_ver <- utils::packageVersion("ggplot2")
fixed_in <- function(u) {                                           # inches taken by the fixed parts of a gtable (not the panels)
  vapply(seq_along(u), function(i) if (grid::unitType(u[i]) == "null") 0 else grid::convertWidth(u[i], "in", valueOnly = TRUE), 0)
}
fixed_in_h <- function(u) {
  vapply(seq_along(u), function(i) if (grid::unitType(u[i]) == "null") 0 else grid::convertHeight(u[i], "in", valueOnly = TRUE), 0)
}
facet_dot <- function(pd, L, row_levels, cap, title, sub, f, vertical_strips, ylab = NULL) {
  ## L: one row per column of the plot (id, gene, facet; in order); pd: id, facet, row, size (% expressed), colz (z)
  fl  <- levels(L$facet); n_g <- L[, .N, by = facet]
  unit_in <- 0.26                                                   # inches per gene column
  row_in  <- 0.34                                                   # inches per cluster row
  ex      <- 0.7                                                    # empty space (in gene columns) on each side of a block
  n_pad <- setNames(integer(length(fl)), fl)
  if (vertical_strips) {
    strip_lab <- setNames(fl, fl)
  } else {
    ## a box with few genes is widened with empty columns until its name fits on short lines (never across the next box);
    ## the name is then wrapped to the width of its box
    n_now  <- n_g$N[match(fl, as.character(n_g$facet))]
    word_w <- vapply(strsplit(fl, " "), function(x) max(nchar(x)), 0) * 0.085 + 0.25      # inches of the longest word
    n_pad  <- setNames(pmax(0L, as.integer(ceiling(word_w / unit_in - 2 * ex - n_now))), fl)
    w_ch   <- pmax(8, floor((n_now + n_pad + 2 * ex) * unit_in / 0.085))
    strip_lab <- setNames(mapply(function(x, w) paste(strwrap(x, w), collapse = "\n"), fl, w_ch), fl)
    if (any(n_pad > 0)) {                                         # empty columns: no dot, no gene name
      pads <- rbindlist(lapply(fl[n_pad > 0], function(fa) data.table(id = sprintf("pad|%s|%d", fa, seq_len(n_pad[[fa]])), facet = fa)))
      lev  <- unlist(lapply(fl, function(fa) c(as.character(L$id[L$facet == fa]), pads[facet == fa, id])))
      pd   <- rbind(pd[, .(id = as.character(id), facet = as.character(facet), row, size, colz)],
                    pads[, .(id, facet, row = factor(row_levels[1], levels = levels(pd$row)), size = 0, colz = 0)])
      pd[, `:=`(id = factor(id, levels = lev), facet = factor(facet, levels = fl))]
    }
  }
  build <- function(ttl, st) ggplot(pd, aes(id, row)) +
    geom_blank() +                                                     # all columns, empty ones included, set the boxes
    geom_point(data = function(d) d[!startsWith(as.character(d$id), "pad|"), ], aes(size = size, colour = colz)) +
    facet_grid(. ~ facet, scales = "free_x", space = "free_x", labeller = labeller(facet = strip_lab)) +
    scale_x_discrete(breaks = function(b) b[!startsWith(b, "pad|")], labels = function(b) sub("^[0-9]+\\|", "", b),
                     expand = expansion(add = ex)) +
    scale_y_discrete(drop = FALSE) +
    scale_radius(range = c(0, 6), limits = c(0, cap), name = paste0("Percent expressed\n(>= ", cap, "% = max size)")) +
    scale_colour_gradient2(low = "#2166AC", mid = "#D9D9D9", high = "#B2182B", midpoint = 0, limits = c(-2.5, 2.5),
                           name = "Average expression\n(scaled z, per gene)") +
    labs(title = ttl, subtitle = st, x = NULL, y = ylab) + theme_classic(base_size = 12) +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 9), axis.text.y = element_text(face = "bold"),
          plot.title = element_text(face = "bold"), plot.title.position = "plot", legend.title = element_text(face = "bold"),
          strip.text.x = element_text(face = "bold", size = 9, angle = if (vertical_strips) 90 else 0, hjust = if (vertical_strips) 0 else 0.5,
                                      margin = margin(4, 4, 4, 4)),
          strip.background = element_rect(fill = "grey92", colour = "grey40"),
          panel.border = element_rect(fill = NA, colour = "grey40"), panel.spacing.x = unit(0.08, "in"),
          plot.margin = margin(12, 18, 12, 12)) +
    (if (gg_ver >= "3.4.0") theme(strip.clip = "off"))
  grDevices::pdf(NULL); dn <- grDevices::dev.cur(); on.exit(grDevices::dev.off(dn), add = TRUE)   # a device to measure text on
  g <- ggplotGrob(build(NULL, NULL))
  w <- sum(fixed_in(g$widths)) + (nrow(L) + sum(n_pad) + 2 * ex * length(fl)) * unit_in + 0.1
  wrap_ch <- max(40, floor((w - 0.4) / 0.105))                      # titles wrapped to the width of the image
  title <- paste(unlist(lapply(strsplit(title, "\n", fixed = TRUE)[[1]], strwrap, width = wrap_ch)), collapse = "\n")
  sub   <- paste(strwrap(sub, wrap_ch), collapse = "\n")
  p <- build(title, sub)
  g <- ggplotGrob(p)
  leg <- grep("^guide-box", g$layout$name)                          # the two legends, one above the other, beside the panels
  leg_h <- tryCatch(max(vapply(leg, function(i) grid::convertHeight(grid::grobHeight(g$grobs[[i]]), "in", valueOnly = TRUE), 0)),
                    error = function(e) 3.6, warning = function(w) 3.6)
  if (!is.finite(leg_h)) leg_h <- 3.6
  h <- sum(fixed_in_h(g$heights)) + max(row_in * length(row_levels), leg_h + 0.2) + 0.1
  save_tiff(p, f, w, h)
  invisible(c(width = w, height = h))
}
dot_plot <- function(L, labs_of, cap, title, sub, f, by_owner = FALSE) {
  if (is.null(L) || !nrow(L)) return(invisible(NULL))
  L <- copy(L)[on_panel == TRUE]
  if (by_owner) L <- L[!duplicated(gene)]                           # all clusters in one plot: a gene once, in its first block
  if (!nrow(L)) return(invisible(NULL))
  short <- ifelse(L$kind == "canonical", "canonical", ifelse(L$kind == "unique", ifelse(grepl("shared", L$block), "FindAllMarkers (shared)", "unique"), "highest genes"))
  L[, facet := if (by_owner) ifelse(kind == "lnc", "lncRNA probes", paste0(labs_of[owner], " | ", short)) else block]
  L[, `:=`(id = factor(sprintf("%04d|%s", seq_len(.N), gene), levels = sprintf("%04d|%s", seq_len(.N), gene)),
           facet = factor(facet, levels = unique(facet)))]
  rows <- unname(labs_of[rev(ord)])                                 # first cluster of ct_spec at the top
  pd <- merge(L[, .(id, gene, facet)], dd_long, by = "gene", allow.cartesian = TRUE)
  pd[, `:=`(row = factor(labs_of[cluster], levels = rows), size = pmin(pct, cap), colz = pmax(pmin(z, 2.5), -2.5))]
  facet_dot(pd, L, rows, cap, title, sub, f, vertical_strips = by_owner)
  invisible(L)
}

## ---- heatmaps: names on the x axis (vertical), no gene-set or cluster bars
heat_plot <- function(L, labs_of, title, f) {
  L <- L[gene %in% rownames(mexp)][!duplicated(gene)]
  if (nrow(L) < 2) return(invisible(NULL))
  z <- pmax(pmin(zrow(mexp[L$gene, , drop = FALSE]), 2), -2)
  rid <- paste0(L$block, "|", L$gene)
  d <- data.table(row = factor(rep(rid, ncol(z)), levels = rev(rid)), col = factor(rep(labs_of[colnames(z)], each = nrow(z)), levels = labs_of[ord]),
                  v = as.vector(z))
  show_rows <- nrow(L) <= 250
  p <- ggplot(d, aes(col, row, fill = v)) + geom_tile() +
    scale_fill_gradient2(low = "navy", mid = "white", high = "firebrick", midpoint = 0, limits = c(-2, 2), name = "z-score\n(per gene)") +
    scale_y_discrete(labels = setNames(L$gene, rid)) + labs(title = paste(strwrap(title, 55), collapse = "\n"), x = NULL, y = NULL) +
    theme_minimal(base_size = 11) +
    theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, face = "bold", size = 11),
          axis.text.y = if (show_rows) element_text(size = 6) else element_blank(), plot.title = element_text(face = "bold"))
  save_tiff(p, f, max(7.5, 0.45 * ncol(z) + 0.085 * max(nchar(labs_of)) + 4.5), min(45, max(6, 0.11 * nrow(L) + 0.085 * max(nchar(labs_of)) + 3)))
}

## ---- all plots, labelled by cell type (code) and by cell state
L_canon <- rbindlist(lapply(ord, function(k) lays[[k]][kind == "canonical"]))
L_uniq  <- rbindlist(lapply(ord, function(k) lays[[k]][kind %in% c("unique", "top")]))
L_lnc   <- if (length(lnc_clusters)) data.table(gene = lnc_genes, kind = "lnc", block = "lncRNA probes", owner = lnc_clusters[1],
                                                 on_panel = lnc_genes %in% rownames(mexp))
L_all_cu <- rbindlist(list(L_canon, L_uniq, L_lnc), use.names = TRUE)
plotted <- list()
for (v in names(versions)) {
  V <- versions[[v]]; labs_of <- V$lab; labs <- unname(labs_of[ord]); vdir <- file.path(ct_dir, V$dir)
  cols <- setNames(unname(cl_cols[ord]), labs)
  tag <- paste0(study, " ", qc_tag, " | ", c(celltype = "cell type", cellstate = "cell state")[[v]])   # as in the figures of the paper
  message("\n---- ", V$dir)
  for (mp in names(maps)) {                                         # flightpath, log-likelihood UMAP, tissue
    d <- copy(maps[[mp]])[, lab := unname(labs_of[cluster])]
    eq <- mp == "Tissue_xy"; sub <- c(Flightpath = "01_flightpath", UMAP_InSituType_logliks = "03_UMAP_InSituType_logliks", Tissue_xy = "02_xy")[[mp]]
    nm <- c(Flightpath = "flightpath", UMAP_InSituType_logliks = "UMAP of InSituType log-likelihoods", Tissue_xy = "tissue (x-y)")[[mp]]
    map_one(d, cols, labs, paste0(tag, "\n", nm), file.path(vdir, sub, paste0("A_all_clusters_", mp, ".tiff")), eq, boxes = !eq)
    map_grid(d, cols, labs, paste0(tag, "\n", nm, ": one panel per cluster"), file.path(vdir, sub, paste0("B_grid_", mp, ".tiff")), eq)
  }
  if (!is.na(sec_c)) for (s in sort(unique(as.character(cells[[sec_c]])))) {   # each tissue section on its own
    d <- cells[get(sec_c) == s, .(x = x_plot, y = y_plot, lab = unname(labs_of[cluster]))]
    map_one(d, cols, labs, paste0(tag, "\ntissue section ", s), file.path(vdir, "02_xy", "per_section", paste0("xy_section_", safe_name(s), ".tiff")), TRUE)
  }
  ## heatmaps of all clusters
  heat_plot(L_canon, labs_of, paste0(tag, "\nall clusters: canonical markers of each cluster (z-score per gene)"),
            file.path(vdir, "06_heatmaps", "all_clusters", "Heatmap_all_clusters_canonical_only.tiff"))
  heat_plot(rbind(L_canon, L_uniq), labs_of, paste0(tag, "\nall clusters: canonical markers, then FindAllMarkers genes of each cluster (z-score per gene)"),
            file.path(vdir, "06_heatmaps", "all_clusters", "Heatmap_all_clusters_canonical_then_unique.tiff"))
  ## dot plots: one per cluster (every cluster), then all clusters in one, at every cap
  for (cap in caps_ct) {
    root <- file.path(vdir, paste0("dotplot_", cap, "pct"))          # renamed to dotplot_<cap>% at the end ('%' is a format sign for tiff())
    for (j in seq_along(ord)) {
      k <- ord[j]; L <- lays[[k]]
      if (!nrow(L[on_panel == TRUE])) { message("no genes to plot for cluster ", k); next }
      nb <- L[on_panel == TRUE, .N, by = block]
      dot_plot(L, labs_of, cap, paste0(tag, "\n", labs_of[[k]], " (cluster ", k, ") - dot size cap ", cap, "%"),
               paste0(paste(sprintf("%s: %d", nb$block, nb$N), collapse = " | "), " (the genes of Table 1, cluster ", k, ")"),
               file.path(root, "01_per_cluster", sprintf("%02d_%s.tiff", j, safe_name(labs_of[[k]]))))
      if (cap == caps_ct[1] && v == "celltype") plotted[[paste("cluster", k)]] <- data.table(plot = paste0("01_per_cluster: ", labs_of[[k]]), position = seq_len(nrow(L)), L)
    }
    dot_plot(L_canon, labs_of, cap, paste0(tag, "\nall clusters: canonical markers of each cluster - dot size cap ", cap, "%"),
             "canonical markers of each cluster (Table 1, column 2), one box per cluster; a gene is shown once, in its first box",
             file.path(root, "03_all_canonical_only.tiff"), by_owner = TRUE)
    dot_plot(L_all_cu, labs_of, cap, paste0(tag, "\nall clusters: canonical markers, then FindAllMarkers genes, then lncRNA probes - dot size cap ", cap, "%"),
             "canonical markers (Table 1, column 2), then FindAllMarkers genes (column 4), one box per cluster, then the lncRNA probes; a gene is shown once, in its first box",
             file.path(root, "04_all_canonical_then_all_unique.tiff"), by_owner = TRUE)
    if (v == "celltype" && cap == caps_ct[1]) {
      plotted[["all_canonical_only"]] <- data.table(plot = "03_all_canonical_only", position = seq_len(nrow(L_canon)), L_canon)
      plotted[["all_canonical_then_all_unique"]] <- data.table(plot = "04_all_canonical_then_all_unique", position = seq_len(nrow(L_all_cu)), L_all_cu)
    }
    to <- file.path(vdir, paste0("dotplot_", cap, "%")); unlink(to, recursive = TRUE)
    if (!file.rename(root, to)) message("could not rename ", root)
    message(V$dir, ": dot plots at cap ", cap, "% done")
  }
  fwrite(data.table(cluster = ord, label = labs, colour = unname(cl_cols[ord])), file.path(vdir, "cluster_colours_used.csv"))
  fwrite(cells[, .(cell_id, cluster, label = unname(labs_of[cluster]))], file.path(vdir, "cells_labelled.csv"))
}

## ---- reading plots: every marker expressed in a cluster, from all 17 lists, one dot plot per cluster (cluster letters), one box per list
dv_u <- unique(dv[, .(gene, cluster, z, pct)], by = c("gene", "cluster"))
for (k in lv_abc) {
  s <- sel[cluster == k][!duplicated(gene)]
  sub_txt <- "markers grouped by cell-type list (one box per list), highest first within each list; values of the run's dot plots"
  if (!nrow(s)) {                                                   # no marker passes: the markers with the highest z here
    s <- dv[cluster == k & z > 0][order(match(cell_type, names(canonical_markers_17)), -z)][!duplicated(gene)]
    s <- s[gene %in% head(s[order(-z), gene], 15)]
    sub_txt <- paste0("no marker passes z >= ", z_min, " and >= ", pct_min, "% here; the 15 markers with the highest z here are shown, by list")
  }
  if (!nrow(s)) next
  L <- data.table(gene = s$gene, facet = s$cell_type)
  L[, `:=`(id = factor(sprintf("%04d|%s", seq_len(.N), gene), levels = sprintf("%04d|%s", seq_len(.N), gene)), facet = factor(facet, levels = unique(facet)))]
  pd <- merge(L, dv_u, by = "gene", allow.cartesian = TRUE)
  pd[, `:=`(row = factor(cluster, levels = rev(lv_abc)), size = pmin(pct, ct_cap_read), colz = pmax(pmin(z, 2.5), -2.5))]
  facet_dot(pd, L, rev(lv_abc), ct_cap_read,
            paste0(study, ": cluster ", k, " - every canonical marker expressed here (z >= ", z_min, ", >= ", pct_min, "% of cells)"), sub_txt,
            file.path(ct_dir, "labelled_by_cluster", "00_reading_each_cluster", paste0("cluster_", k, ".tiff")),
            vertical_strips = TRUE, ylab = "InSituType cluster")
}

## ---- ct-excel
label_check <- merge(sel, ct_spec[, .(cluster, code, marker_list)], by = "cluster")[cell_type == marker_list,
               .(cluster, code, cell_type, gene, z, pct, highest_in, highest_here)]
fwrite(label_check, file.path(ct_dir, "label_check_canonical_reddest.csv"))
final_tab <- merge(table2, table1, by = "Cluster")
fwrite(final_tab, file.path(ct_dir, "Final_table.csv"))
fwrite(table1, file.path(ct_dir, "Table1_markers_per_cluster.csv")); fwrite(table2, file.path(ct_dir, "Table2_cell_types.csv"))
fwrite(evidence, file.path(ct_dir, "checks", "naming_evidence_per_cluster.csv"))
fwrite(name_check, file.path(ct_dir, "checks", "name_vs_evidence.csv"))
writeLines(c("dot plots: boxed layout (one box per block of genes; every cluster has a plot)", format(Sys.time(), "%Y-%m-%d %H:%M")),
           file.path(ct_dir, "checks", "plot_layout_version.txt"))   # read by the page: plots made by this version of the script
lnc_tab <- fam[gene %in% lnc_genes, .(gene, cluster, pct.1, pct.2, avg_log2FC, p_val_adj, rank_pct1, rank_logFC,
                                      unique_in_top_N = paste(gene, cluster) %in% uniq[, paste(gene, cluster)])]
lnc_tab <- rbind(lnc_tab, data.table(gene = setdiff(lnc_genes, lnc_tab$gene), cluster = "not significant in any cluster"), fill = TRUE)
sheets <- list(
  `1_Table1_markers`      = table1,
  `2_Table2_cell_types`   = table2,
  `3_Canonical_expressed` = sel[, .(cell_type, cluster, rank_in_cluster, gene, z, pct, highest_in, highest_here, list_specific)],
  `4_Naming_evidence`     = merge(evidence, data.table(cluster = lv_abc, reasoning = gsub("\\*", "", vapply(lv_abc, because_text, ""))), by = "cluster"),
  `5_Lists_per_cluster`   = tally[, .(cluster, rank_list, cell_type, n_on_panel, n_expressed, pct_of_list, n_highest_here,
                                      n_list_specific_highest, mean_z, mean_pct, top_genes)],
  `6_Unique_topN`         = uniq[, .(cluster, rank_unique, gene, pct.1, pct.2, avg_log2FC, p_val_adj, rank_pct1, rank_logFC,
                                     plotted = paste(cluster, gene) %in% uniq_plot[, paste(cluster, gene)])],
  `7_lncRNAs`             = lnc_tab,
  `8_Genes_per_dotplot`   = rbindlist(plotted, fill = TRUE),
  `9_DotPlot_values`      = dd_long[gene %in% unique(rbindlist(plotted, fill = TRUE)$gene)][, label_cell_type := versions$celltype$lab[cluster]][
                              , label_cell_state := versions$cellstate$lab[cluster]],
  `11_Name_check`         = name_check,
  `12_Values_agreement`   = values_agreement,
  `10_Settings`           = data.table(setting = c("results of the clustering", "number of clusters", "dot-plot values read (cap)", "z_min", "pct_min",
                                                   "top_n_unique", "n_unique_plot", "caps of the labelled dot plots", "lncRNAs of interest"),
                                       value = c(n_dir, n_used, paste0(ct_cap_read, "%"), z_min, paste0(pct_min, "%"), top_n_unique, n_unique_plot,
                                                 paste0(caps_ct, "%", collapse = ", "), paste(lnc_genes, collapse = ", "))))
wb <- createWorkbook()
head_st <- createStyle(textDecoration = "bold", fgFill = "#DDEBF7", wrapText = TRUE, valign = "top")
wrap_st <- createStyle(wrapText = TRUE, valign = "top")
for (nm in names(sheets)) {
  x <- as.data.frame(sheets[[nm]]); addWorksheet(wb, nm); writeData(wb, nm, x, headerStyle = head_st)
  wide <- nm %in% c("1_Table1_markers", "4_Naming_evidence")
  setColWidths(wb, nm, cols = seq_len(ncol(x)), widths = if (wide) 45 else 16)
  if (wide && nrow(x)) addStyle(wb, nm, wrap_st, rows = 2:(nrow(x) + 1), cols = seq_len(ncol(x)), gridExpand = TRUE)
  freezePane(wb, nm, firstRow = TRUE)
}
xl <- file.path(ct_dir, paste0("Final_celltyping_", run_name, ".xlsx"))
saveWorkbook(wb, xl, overwrite = TRUE)
message("Cell typing done: ", nrow(table2), " clusters named; tables, plots and ", basename(xl), " in ", ct_dir)
