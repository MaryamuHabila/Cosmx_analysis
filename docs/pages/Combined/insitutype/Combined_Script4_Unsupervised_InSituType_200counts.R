## =============================================================================
## Combined_Script4_Unsupervised_InSituType_200counts.R - ONE unsupervised InSituType clustering of Control, TAA and AAA together
## Lives in: /Users/maryamuhabilausman/Desktop/Cosmx_analysis/Unsupervised_clustering_latest/Combined/Combined_Script4_Unsupervised_InSituType_200counts.R
## =============================================================================
## All R code of the workbook page "Combined_Control_TAA_and_AAA_200counts" (Combined_Control_TAA_and_AAA_200counts.qmd), plus the cell-type score and marker
## heatmaps, which are kept here but not shown on the page.
##
## STEP 1  joins the three QC-filtered objects, one per slide, into ONE COMBINED OBJECT:
##           Control  QC03_04_05_06_07_08_minus_one_09_200counts   (QC 03 < 200 transcripts, QC 08 log2(SBR) < -1)
##           TAA      QC03_04_05_06_07_08_09_200counts             (QC 03 < 200 transcripts, QC 08 log2(SBR) < 0)
##           AAA      QC03_04_05_06_07_08_09_200counts             (QC 03 < 200 transcripts, QC 08 log2(SBR) < 0)
##         The paths come from config_Control.yaml, config_TAA.yaml and config_AAA.yaml (paths: qc_counts_dir), as on
##         the three Quality control pages. Saved as 00_combined_object/Combined_Control_TAA_and_AAA_200counts.RDS in the results folder.
## STEP 2  runs the unsupervised InSituType clustering ONCE, on all cells of the three slides (Python script; hours).
##         A finished run already in the results folder is used as it is; nothing is ever deleted.
##         use_existing_run <- TRUE (the default) never starts the clustering again: the finished run is used even if
##         the input objects were saved again since; the script stops instead if no finished run is found.
## STEP 3  prints the tables of the page and writes its maps, heatmaps and tables to N<n>/09_R_simplified_heatmaps_and_tables/.
## STEP 4  cell typing: canonical markers expressed in each cluster + unique FindAllMarkers genes -> names, tables, plots
##         and the Excel workbook in <results folder>/N<n>/Celltyping_results/ (replaced at every run; 00_cache is kept).
## Run this script first, then render the page.
## Results folder: /Volumes/Untitled 2/Celltyping_Dec/Combined_Control_200counts_minus08_set2_TAA_and_AAA_200counts
## Methods: Danaher P et al. (2022) Insitutype: likelihood-based cell typing for single cell spatial
##   transcriptomics. bioRxiv doi:10.1101/2022.10.19.512902; https://github.com/Nanostring-Biostats/InSituType
## RUN: step by step (Cmd+Enter), or  source("Combined_Script4_Unsupervised_InSituType_200counts.R", echo = TRUE)
## =============================================================================

## ---- setup
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(yaml) })

## ---- the run: three QC-filtered objects (one per slide) joined into ONE object, then clustered once
run_name   <- "Combined_Control_TAA_and_AAA_200counts"                      # name of this run, of its workbook page and of the combined object
study      <- run_name                       # used in plot titles and figure folders
study_long <- "three aortic tissues (Control, TAA and AAA)"
qc_n       <- 200                                  # QC 03 threshold of all three inputs (transcripts per cell)
res_dir    <- "/Volumes/Untitled 2/Celltyping_Dec/Combined_Control_200counts_minus08_set2_TAA_and_AAA_200counts"   # <- change here: results folder of this combined run
studies <- data.table(
  study   = c("Control", "TAA", "AAA"),
  tissue  = c("Non-diseased supra-infrarenal abdominal aorta", "Thoracic aortic aneurysm (TAA)", "Abdominal aortic aneurysm (AAA)"),
  config  = c("/Users/maryamuhabilausman/Desktop/Cosmx_analysis/Unsupervised_clustering_latest/Control/config_Control.yaml",
              "/Users/maryamuhabilausman/Desktop/Cosmx_analysis/Scripts_TAA_Final_Dec_2026/config_TAA.yaml",
              "/Users/maryamuhabilausman/Desktop/Cosmx_analysis/Unsupervised_clustering_latest/AAA/config_AAA.yaml"),   # <- change here
  ## the QC combination of each slide, as made by its Quality control page (%d = qc_n);
  ## where two are given (separated by |), the first one whose object exists is used
  qc_tags = c("QC03_04_05_06_07_08_minus_one_09_%dcounts",
              "QC03_04_05_06_07_08_09_%dcounts",
              "QC03_04_05_06_07_08_09_%dcounts|QC03_04_05_06_07_08_minus_one_09_%dcounts"))
## the QC-filtered object of a slide: <paths: qc_counts_dir>/<QC combination>/seurat_QC_filtered_removed_<QC combination>.RDS
find_input <- function(config, qc_tags) {
  cfg  <- read_yaml(config, fileEncoding = "UTF-8")
  tags <- sprintf(strsplit(qc_tags, "|", fixed = TRUE)[[1]], qc_n)
  f    <- file.path(cfg$paths$qc_counts_dir, tags, paste0("seurat_QC_filtered_removed_", tags, ".RDS"))
  hit  <- which(file.exists(f))
  if (!length(hit)) stop("QC-filtered object not found; looked for:\n  ", paste(f, collapse = "\n  "),
                         "\nRun the Quality control page of this slide first, or check qc_tags")
  c(qc_tag = tags[hit[1]], in_file = f[hit[1]])
}
found_in <- t(mapply(find_input, studies$config, studies$qc_tags, USE.NAMES = FALSE))
studies[, `:=`(qc_tag = found_in[, "qc_tag"], in_file = found_in[, "in_file"])]
comb_dir   <- file.path(res_dir, "00_combined_object")                  # the combined object and its tables
comb_file  <- file.path(comb_dir, paste0(run_name, ".RDS"))              # THE COMBINED OBJECT
py_dir     <- "/Users/maryamuhabilausman/Desktop/Cosmx_analysis/Unsupervised_clustering_latest/terminal/Bypass_completed_run"   # <- change here
py_file    <- ""   # <- change here: the clustering script; "" = the one script in py_dir with "Combined" in its name, else the Control script
if (!nzchar(py_file)) {
  hit <- list.files(py_dir, "^unsupervised_insitutype.*[Cc]ombined.*\\.py$", full.names = TRUE)
  py_file <- if (length(hit) == 1) hit else file.path(py_dir, "unsupervised_insitutype_Control_200counts_minus08_allgenes.py")
}
caps_shown <- c(12, 18)                                # dot-plot caps (%) shown on the page
dpi        <- 300
fmt        <- function(n) format(n, big.mark = ",", scientific = FALSE, trim = TRUE)
safe_name  <- function(x) gsub("[^A-Za-z0-9]+", "_", x)       # as in the Python script

## =============================================================================
## STEP 1: THE THREE QC-FILTERED OBJECTS ARE JOINED INTO ONE COMBINED OBJECT
## =============================================================================
force_rebuild_combined <- FALSE   # <- TRUE: build the combined object again even if it is newer than the three inputs
print(studies[, .(study, qc_tag, in_file)])
dir.create(comb_dir, recursive = TRUE, showWarnings = FALSE)
comb_csv  <- file.path(comb_dir, c("combined_object_inputs.csv", "combined_object_sections.csv", "combined_object_summary.csv"))
need_comb <- force_rebuild_combined || !all(file.exists(c(comb_file, comb_csv))) ||
  max(file.mtime(studies$in_file)) > file.mtime(comb_file)
if (!need_comb) {
  message("the combined object is newer than the three inputs - not rebuilt: ", comb_file)
} else {
  suppressPackageStartupMessages({ library(Matrix); library(SeuratObject) })
  get_counts <- function(o, a) {
    x <- tryCatch(SeuratObject::LayerData(o, assay = a, layer = "counts"), error = function(e) NULL)
    if (is.null(x)) x <- SeuratObject::GetAssayData(o, assay = a, slot = "counts")
    as(as(x, "CsparseMatrix"), "dgCMatrix")
  }
  ## 1. read the three objects; the slide name goes in front of every cell name
  parts <- list()
  for (i in seq_len(nrow(studies))) {
    s <- studies$study[i]
    message("reading ", s, ": ", studies$in_file[i])
    o <- readRDS(studies$in_file[i])
    stopifnot("input is not a Seurat object" = inherits(o, "Seurat"))
    for (a in SeuratObject::Assays(o)) {                                   # one counts layer per assay
      nl <- tryCatch(length(SeuratObject::Layers(o[[a]], search = "counts")), error = function(e) 1L)
      if (nl > 1) o <- SeuratObject::JoinLayers(o, assay = a)
    }
    cnt <- lapply(setNames(nm = SeuratObject::Assays(o)), function(a) get_counts(o, a))
    md  <- o[[]]
    stopifnot("metadata and counts list different cells" = identical(rownames(md), colnames(cnt$RNA)))
    md[] <- lapply(md, function(v) if (is.factor(v)) as.character(v) else v)
    md$original_cell_id <- rownames(md)
    md$study     <- s                                                       # which slide
    md$condition <- s
    new_id <- paste0(s, "_", rownames(md))
    rownames(md) <- new_id
    cnt <- lapply(cnt, function(m) { colnames(m) <- new_id; m })
    parts[[s]] <- list(md = md, cnt = cnt)
    rm(o); invisible(gc())
  }
  ## 2. the same assays and the same genes on all three slides (all three use the CosMx 6K panel)
  assays <- Reduce(intersect, lapply(parts, function(p) names(p$cnt)))
  stopifnot("the RNA assay is missing from an object" = "RNA" %in% assays)
  for (a in assays) {
    g1 <- rownames(parts[[1]]$cnt[[a]])
    for (p in parts) if (!setequal(rownames(p$cnt[[a]]), g1)) stop("the three objects do not hold the same features in assay ", a)
  }
  ## 3. a tissue section name must belong to one slide only
  if (anyDuplicated(unlist(lapply(parts, function(p) unique(as.character(p$md$section_id)))))) {
    message("a section name occurs on more than one slide - the slide name is put in front of every section name")
    for (s in names(parts)) parts[[s]]$md$section_id <- paste0(s, "_", parts[[s]]$md$section_id)
  }
  ## 4. metadata columns of different types on different slides: numbers stay numbers, anything else becomes text
  for (cl in unique(unlist(lapply(parts, function(p) names(p$md))))) {
    ty <- unique(unlist(lapply(parts, function(p) if (cl %in% names(p$md)) class(p$md[[cl]])[1])))
    if (length(ty) > 1) for (s in names(parts)) if (cl %in% names(parts[[s]]$md))
      parts[[s]]$md[[cl]] <- if (all(ty %in% c("integer", "numeric"))) as.numeric(parts[[s]]$md[[cl]]) else as.character(parts[[s]]$md[[cl]])
  }
  ## 5. join: raw counts side by side (same gene order), metadata one slide under the other
  cnt_all <- lapply(setNames(nm = assays), function(a) {
    g1 <- rownames(parts[[1]]$cnt[[a]])
    do.call(cbind, unname(lapply(parts, function(p) p$cnt[[a]][g1, , drop = FALSE])))
  })
  md_all <- as.data.frame(rbindlist(lapply(parts, function(p) as.data.table(p$md)), fill = TRUE))
  rownames(md_all) <- unlist(lapply(parts, function(p) rownames(p$md)), use.names = FALSE)
  md_all$sample_id <- as.character(md_all$section_id)
  stopifnot("cell names are not unique" = !anyDuplicated(rownames(md_all)),
            "metadata and counts differ" = identical(rownames(md_all), colnames(cnt_all$RNA)))
  obj <- SeuratObject::CreateSeuratObject(counts = cnt_all$RNA, assay = "RNA", meta.data = md_all)
  for (a in setdiff(assays, "RNA")) obj[[a]] <- SeuratObject::CreateAssayObject(counts = cnt_all[[a]])
  ## 6. checks: every cell of the three objects is in the combined object, with its transcript count unchanged
  n_in <- vapply(parts, function(p) nrow(p$md), 1L)
  stopifnot("cells lost or added" = ncol(obj) == sum(n_in),
            "transcripts per cell changed" = all(Matrix::colSums(get_counts(obj, "RNA")) == md_all$nCount_RNA))
  base::saveRDS(obj, comb_file)
  message("saved THE COMBINED OBJECT: ", comb_file, " (", fmt(ncol(obj)), " cells x ", fmt(nrow(obj)), " genes)")
  ## 7. tables and plot of the combined object (shown on the workbook page)
  inputs_tab <- studies[, .(study, tissue, qc_combination = qc_tag,
                            cells = unname(n_in[study]),
                            genes = vapply(study, function(s) nrow(parts[[s]]$cnt$RNA), 1L, USE.NAMES = FALSE),
                            transcripts = vapply(study, function(s) sum(parts[[s]]$md$nCount_RNA), 0, USE.NAMES = FALSE),
                            tissue_sections = vapply(study, function(s) uniqueN(parts[[s]]$md$section_id), 1L, USE.NAMES = FALSE),
                            section_names = vapply(study, function(s) paste(unique(as.character(parts[[s]]$md$section_id)), collapse = ", "), "", USE.NAMES = FALSE),
                            input_file = in_file)]
  sections_tab <- as.data.table(md_all)[, .(cells = .N, transcripts = sum(nCount_RNA),
                                            median_transcripts_per_cell = as.numeric(median(nCount_RNA)),
                                            median_genes_per_cell = as.numeric(median(nFeature_RNA))), by = .(study, section_id)]
  summary_tab <- data.table(combined_object = basename(comb_file), slides = nrow(studies),
                            tissue_sections = uniqueN(md_all$section_id), cells = ncol(obj), genes = nrow(obj),
                            transcripts = sum(md_all$nCount_RNA), assays = paste(assays, collapse = ", "))
  fwrite(inputs_tab, comb_csv[1]); fwrite(sections_tab, comb_csv[2]); fwrite(summary_tab, comb_csv[3])
  p_sec <- ggplot(sections_tab, aes(factor(section_id, levels = section_id), cells, fill = factor(study, levels = studies$study))) +
    geom_col() + geom_text(aes(label = fmt(cells)), vjust = -0.3, size = 3) +
    scale_fill_manual(values = c(Control = "#2A7F78", TAA = "#B5651D", AAA = "#A3283C"), name = "Slide") +
    theme_minimal(base_size = 12) + theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    labs(x = "tissue section", y = "cells", title = paste0("The combined object: ", fmt(ncol(obj)), " cells from ",
                                                           nrow(sections_tab), " tissue sections of 3 slides"))
  ggsave(file.path(comb_dir, "00_cells_per_section.png"), p_sec, width = 12, height = 5.5, dpi = dpi, bg = "white")
  rm(parts, obj, cnt_all, md_all); invisible(gc())
}

## =============================================================================
## STEP 2: RUN THE CLUSTERING ONCE, ON ALL CELLS OF THE THREE SLIDES
## (this script only; the workbook page reads the results)
## =============================================================================
force_rerun      <- FALSE   # <- TRUE: move the results to an _archive_ folder and run the clustering again
use_existing_run <- TRUE    # <- TRUE: never cluster again; use the finished run in res_dir, whatever RUN_INPUT.txt says
python_bin       <- ""      # <- leave "" to search; or give the Python that has the packages, e.g. "/opt/anaconda3/bin/python3"
                            #    (still needed with use_existing_run: STEP 4 redraws the flightpath with it, in seconds)

stopifnot("clustering script not found - check py_dir / py_file" = file.exists(py_file))
message("clustering script: ", py_file)
message("results:           ", res_dir)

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
message("python:            ", python_bin)

## which inputs a finished run was made from (the three QC-filtered objects: path, size, date)
stamp_file <- file.path(res_dir, "RUN_INPUT.txt")
done_file  <- file.path(res_dir, "RUN_COMPLETE.txt")
in_info    <- file.info(studies$in_file)
stamp_now  <- paste(studies$study, normalizePath(studies$in_file), format(in_info$size, scientific = FALSE),
                    format(in_info$mtime, "%Y-%m-%d %H:%M:%S"), sep = " | ")
run_dirs   <- grep("^N[0-9]+$", basename(list.dirs(res_dir, recursive = FALSE)), value = TRUE)
finished   <- any(file.exists(file.path(res_dir, run_dirs, "cells_cluster.csv")))
if (force_rerun && length(setdiff(list.files(res_dir), c(basename(comb_dir), grep("^_archive_", list.files(res_dir), value = TRUE))))) {
  arch <- file.path(res_dir, paste0("_archive_", format(Sys.time(), "%Y%m%d_%H%M%S"))); dir.create(arch)
  for (f in setdiff(list.files(res_dir), c(basename(comb_dir), basename(arch), grep("^_archive_", list.files(res_dir), value = TRUE))))
    stopifnot(file.rename(file.path(res_dir, f), file.path(arch, f)))
  message("force_rerun = TRUE: the earlier results were moved to ", arch, " (nothing deleted)")
  finished <- FALSE
} else if (finished && !file.exists(stamp_file)) {
  ## a finished run made outside this script (e.g. in the Terminal): used as it is, never deleted
  message("a finished clustering was found in res_dir (", paste(run_dirs, collapse = ", "), "): it is used as it is. ",
          "Set force_rerun <- TRUE to run it again.")
  writeLines(stamp_now, stamp_file)
  writeLines(c(format(Sys.time(), "%Y-%m-%d %H:%M"), "finished run found in res_dir and used as it is"), done_file)
}
same_input <- file.exists(stamp_file) && identical(readLines(stamp_file), stamp_now)
## use_existing_run = TRUE: the finished clustering in res_dir is used as it is and InSituType is never started again,
## even if the three input objects were saved again since (other size or date than in RUN_INPUT.txt).
## RUN_INPUT.txt is left as it is (the record of the files the run was made from); the cell check of STEP 3
## (check_cells_clustered_vs_combined_object.csv) shows whether the clustered cells are those of the current objects.
if (use_existing_run && !force_rerun) {
  if (!finished) stop("use_existing_run = TRUE but there is no finished clustering (N<n>/cells_cluster.csv) in ", res_dir,
                      " - nothing was run")
  if (!same_input) message("NOTE: the input objects differ from RUN_INPUT.txt (path, size or date); ",
                           "the existing clustering is used anyway (use_existing_run = TRUE). ",
                           "Check check_cells_clustered_vs_combined_object.csv further down.")
  if (!file.exists(done_file))
    writeLines(c(format(Sys.time(), "%Y-%m-%d %H:%M"), "existing run used as it is (use_existing_run = TRUE)"), done_file)
  same_input <- TRUE        # skips the stop() and the clustering below
}
if (!force_rerun && file.exists(stamp_file) && !same_input)
  stop("res_dir holds a clustering made from other input objects (see RUN_INPUT.txt).\n",
       "Set force_rerun <- TRUE to move it to an _archive_ folder and run the clustering again.")
if (same_input && file.exists(done_file) && !force_rerun) {
  message("the clustering of these three objects is already finished (", readLines(done_file)[1], ") - not run again")
} else {
  dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(stamp_now, stamp_file)
  unlink(done_file)
  log_file <- file.path(res_dir, "run_log.txt")
  ## the three QC-filtered objects go to the clustering script with their slide names (Control=..., TAA=..., AAA=...),
  ## which joins them into one table of cells before clustering (checked against the combined object afterwards)
  help_txt <- suppressWarnings(system2(python_bin, c(shQuote(py_file), "--help"), stdout = TRUE, stderr = TRUE))
  one_flag <- any(grepl("--input\\s+\\S+\\s+\\[\\S+\\s+\\.\\.\\.\\]", help_txt))     # --input A B C  (else --input A --input B ...)
  inp      <- shQuote(paste0(studies$study, "=", normalizePath(studies$in_file)))
  in_args  <- if (one_flag) c("--input", inp) else as.vector(rbind("--input", inp))
  args <- c(shQuote(py_file), in_args, "--output", shQuote(res_dir), "--rscript", shQuote(file.path(R.home("bin"), "Rscript")))
  message("starting the clustering of the three slides together (this takes hours; messages also go to ", log_file, ") ...")
  cmd <- paste(shQuote(python_bin), "-u", paste(args, collapse = " "), "2>&1 | tee -a", shQuote(log_file),
               "; exit ${PIPESTATUS[0]}")
  status <- system2("bash", c("-c", shQuote(cmd)))
  run_dirs <- grep("^N[0-9]+$", basename(list.dirs(res_dir, recursive = FALSE)), value = TRUE)
  if (!identical(as.integer(status), 0L) || !any(file.exists(file.path(res_dir, run_dirs, "cells_cluster.csv"))))
    stop("the clustering stopped with an error - see the messages above or ", log_file,
         ". Start this script again to resume.")
  writeLines(c(format(Sys.time(), "%Y-%m-%d %H:%M"), studies$in_file), done_file)
  message("clustering finished")
}

## ---- results
stopifnot("no finished clustering in res_dir - run the R script Combined_Script4_Unsupervised_InSituType_200counts.R first" =
            file.exists(file.path(res_dir, "RUN_COMPLETE.txt")))
ev_dir <- file.path(res_dir, "00_choose_n_evidence")
chosen_f <- file.path(ev_dir, "chosen_n_report.txt")
n_used <- if (file.exists(chosen_f)) {                          # number of clusters chosen by the run
  as.integer(sub("^chosen n = ", "", readLines(chosen_f)[1]))
} else {                                                        # a run made with --n-override: its one N<n> folder
  nd <- grep("^N[0-9]+$", basename(list.dirs(res_dir, recursive = FALSE)), value = TRUE)
  if (length(nd) != 1) stop("no chosen_n_report.txt and not exactly one N<n> folder in ", res_dir)
  as.integer(sub("^N", "", nd))
}
n_dir  <- file.path(res_dir, paste0("N", n_used))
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
  intro <- sprintf(paste0("A range of candidate numbers (%s) was tested, because the number of cell populations in the %s is not ",
                          "known in advance: the smallest numbers separate only the main cell classes of the aortic wall, the larger ones ",
                          "also split those classes into states. "), cand_txt, study_long)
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
fread(file.path(res_dir, "background_per_section.csv"))

## ---- cohorts
params[parameter %in% c("cohort_columns", "n_cohorts")]

## ---- evidence
if (is.null(ev)) cat("No evidence table: the number of clusters was set by hand (--n-override).\n") else {
  evt <- copy(ev)[, `:=`(heldout_ll_per_cell = round(heldout_ll_per_cell, 2), z_vs_prev = round(z_vs_prev, 2),
                         ARI_between_seeds = round(ARI_between_seeds, 2))]
  evt[, intersect(c("n", "heldout_ll_per_cell", "z_vs_prev", "ARI_between_seeds", "min_distinct_genes", "smallest_cluster_pct_test",
                    "n_clusters_gt80pct_one_section", "n_clusters_gt90pct_one_condition", "pass_all"), names(evt)), with = FALSE]
}

## ---- why this number of clusters (the text shown on the page)
cat(n_story(), "\n")

## ---- cluster-key
key <- fread(file.path(n_dir, "cluster_key_and_counts.csv"))
key[, intersect(c("cluster", "n_cells", "pct_cells", "mean_posterior", "median_transcripts", "top_section",
                  "pct_from_top_section", "n_sections_with_5pct"), names(key)), with = FALSE]

## ---- check: the cells clustered are the cells of the combined object
cc_all   <- fread(file.path(n_dir, "cells_cluster.csv"))
sec_comb <- fread(file.path(comb_dir, "combined_object_sections.csv"))
cond_col <- intersect(c("condition", "study", "dataset", "label"), names(cc_all))[1]
sec_col  <- intersect(c("section", "section_id"), names(cc_all))[1]
chk <- data.table(check = "cells, all three slides", combined_object = sum(sec_comb$cells), clustered = nrow(cc_all))
if (!is.na(cond_col)) {
  per <- cc_all[, .N, by = cond_col]; setnames(per, cond_col, "slide")
  chk <- rbind(chk, data.table(check = paste0("cells, ", studies$study),
                               combined_object = vapply(studies$study, function(s) sum(sec_comb[study == s, cells]), 0, USE.NAMES = FALSE),
                               clustered = vapply(studies$study, function(s) sum(per[slide == s, N]), 0, USE.NAMES = FALSE)))
}
if (!is.na(sec_col))
  chk <- rbind(chk, data.table(check = "cells per tissue section (all sections)", combined_object = nrow(sec_comb),
                               clustered = ifelse(identical(sort(sec_comb$cells), sort(cc_all[, .N, by = sec_col]$N)), nrow(sec_comb), NA_integer_)))
chk[, same := combined_object == clustered]
fwrite(chk, file.path(comb_dir, "check_cells_clustered_vs_combined_object.csv"))
chk

## ---- cells of each slide in each cluster
pc_file <- file.path(n_dir, "cluster_counts_per_condition.csv")
if (file.exists(pc_file)) fread(pc_file) else if (!is.na(cond_col)) {
  pc <- dcast(cc_all[, .N, by = c("cluster", cond_col)], as.formula(paste("cluster ~", cond_col)), value.var = "N", fill = 0)
  pc[order(match(cluster, key$cluster))]
} else cat("No slide column in cells_cluster.csv\n")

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
used_file <- c(list.files(file.path(res_dir, "_export_from_rds"), "^canonical_markers\\.csv$", recursive = TRUE, full.names = TRUE),
               file.path(res_dir, "_export_from_rds", "canonical_markers.csv"))[1]   # exported marker lists (the same for every slide)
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
## STEP 4: CELL TYPING - canonical markers expressed in each cluster + unique FindAllMarkers genes
## =============================================================================
## A. For each of the 17 cell types, the canonical markers expressed in each cluster are read from the run's own
##    dot-plot values (dotplot_18%/NN_<cell type>_values.csv) and ranked from highest to lowest expression.
## B. All markers expressed in a cluster, from all 17 lists, are put side by side (one dot plot per cluster) and
##    counted per list; the cluster is named after the list whose markers are expressed most, and most specifically.
## C. Unique genes: FindAllMarkers_significant.csv ranked by pct.1 within each cluster; a gene is unique to a
##    cluster when it is among that cluster's top N and among no other cluster's top N.
## D. Table 1 (markers), Table 2 (names), plots labelled by cell type and by cell state, Excel workbook.
## Everything goes to <results folder>/N<n>/Celltyping_results/ (N14/Celltyping_results), which is emptied first (00_cache is kept).

## ---- ct-settings
ct_dir        <- file.path(n_dir, "Celltyping_results")       # results of the cell typing: N<n>/Celltyping_results (replaced at every run)
ct_cap_read   <- 18      # dot-plot values the markers are read from (z and % expressed are the same at every cap)
z_min         <- 1       # "clearly red": scaled average expression at least 1 (z, across clusters)
pct_min       <- 5       # "a visible dot": detected in at least 5% of the cluster's cells
top_n_unique  <- 350     # unique genes: the top N genes of each cluster ranked by pct.1, kept if in no other cluster's top N
n_unique_plot <- 20      # unique genes shown in the dot plots: the first 20 by pct.1
caps_ct       <- c(10, 12, 15, 18)                              # dot-plot caps (%) of the labelled dot plots
lnc_genes     <- c("LINC02398", "AC005332.9", "AC024901.1-1", "AC024901.1-2", "AC024901.1-3")   # lncRNAs of interest
lnc_show_codes <- c("SMC1", "SMC2")   # the dot plots of these clusters always show the lncRNA block (as well as clusters with an lncRNA among their unique genes)

## the names given to the clusters (decided from the evidence of chunks ct-read to ct-evidence; see the page).
## Rows are in the order used in the legends and plots. marker_list = the canonical list that names the cluster
## ("" when no list does); basis = the genes the cell state rests on.
## The names are ALIGNED with the separate Control, TAA and AAA runs: a code (SMC1, SMC2, Fib1, Mac1, Mac2, ...) and a cell
## state mean the same as there; matched_state is the shared name under which a state is compared (two clusters can share
## it, e.g. the lambda and kappa plasma cells = Plasma cells).
## Cluster n (KRT18+) is named 'VSMC-derived KRT18+ stressed cells' (cell type) / 'KRT18+ dedifferentiated VSMCs' (cell state):
## a cell type of its own, NEVER pooled with the smooth muscle cells (SMC1, SMC2); it is compared only with KRT18+ cells.
ct_spec <- fread(sep = "|", quote = "", colClasses = "character", text = "
cluster|cell_type|code|cell_state|marker_list|basis|matched_state
c|Smooth muscle cells|SMC1|Contractile SMCs|Smooth muscle|the contractile genes ACTA2, MYH11, ITGA8, TAGLN, MYL9, TPM2, CARMN and FLNA are highest here, and TPM2, MYL9 and ACTA2 lead its FindAllMarkers list; the contractile SMCs (SMC1) of the separate Control, TAA and AAA runs|Contractile SMCs
d|Smooth muscle cells|SMC2|Synthetic SMCs|Smooth muscle|smooth muscle genes are expressed but below cluster c, while ADIRF, PDGFA, C11orf96, FBXO32 and NDUFA4L2 are highest here; its unique genes are led by hypoxia and stress-response genes (ANGPTL4, HILPDA, ENO2, SLC2A1, RELA, SMAD7) with matrix genes (LOX, SERPINE2, MMP19), and secreted genes (IL6, VEGFA, SERPINE1, THBS2, CCL2, TNC) are among its FindAllMarkers genes: modulated, synthetic SMCs, as SMC2 of the separate TAA and AAA runs|Synthetic SMCs
j|Fibroblasts|Fib1|Adventitial fibroblasts|Fibroblast|COL6A3, LUM, DCN, FBLN1, PCOLCE, SFRP2, FBN1, C1S, PLA2G2A, MMP2, MXRA8 and CXCL14 are highest here, the genes that define the adventitial fibroblasts (Fib1) of the separate Control (SFRP2, MXRA8), TAA (DCN, CXCL14, FBLN1, SFRP2, PLA2G2A) and AAA (FBLN1, C1S, MMP2, NNMT) runs; POSTN, COL15A1, THY1 and CFH lead its unique genes, and basement-membrane and mural genes (COL4A1, COL4A2, NOTCH3, MCAM, CCL19) are also highest here, so it includes fibroblasts around small vessels. It is the only fibroblast cluster, so it also holds the cells of the TAA activated and AAA matrix fibroblasts|Adventitial fibroblasts
m|Endothelial cells|EC|Microvascular ECs|Endothelial|the core endothelial genes VWF, CDH5, NOS3, TEK, PTPRM, PLVAP, EMCN and LIFR are highest here; PLVAP and EMCN mark microvascular endothelium such as the vasa vasorum. The cluster is small and has no significant FindAllMarkers gene, so its place in the tissue (lining the lumen and small vessels) is the check that matters|Microvascular ECs
k|Macrophages|Mac1|Inflammatory macrophages|Macrophage|CD14, MARCO, CYBB, ITGAM, CCL3, CD68, CTSS, LYZ and S100A9 are highest here, and SPP1, MMP9, CHI3L1, FBP1, MMP12 and TREM1 lead its unique genes: lipid-associated, matrix-degrading inflammatory macrophages, the profile of Mac1 of the separate TAA run (SPP1, CHI3L1, FBP1, MMP12)|Inflammatory macrophages
l|Macrophages|Mac2|Tissue-resident macrophages|Macrophage|MS4A6A, MS4A7, F13A1, CD163, SLCO2B1, STAB1, FOLR2, MERTK and HMOX1 are highest here, the profile of tissue-resident macrophages (Mac2 of the separate runs)|Tissue-resident macrophages
i|Lymphocytes|T|Naive/memory T cells|T cell|SPOCK2, TRBC1, TRBC2, IL7R, CD6, CTLA4, CD2, CD3E, LCK and TRAC are highest here; NK genes (GNLY, CCL5, GZMK) are also raised, so the few NK cells sit here|T and B lymphocytes
f|Lymphocytes|B|B cells|B cell|CXCR5, MS4A1, TNFRSF13C, CD22, CD79A, CD19, BLK and SPIB are highest here; like the TAA B cells, its unique genes also hold genes of the KRT18+ stressed profile (VPS29, PTK2, COX20, BMI1)|T and B lymphocytes
a|Plasma cells|PlasmaL|Lambda plasma cells|Plasma cell|IGHG1/2, IGHA1, JCHAIN, MZB1, DERL3, XBP1 and the lambda light chain IGLC1/2 are highest here, and IGLC1/2 and IGLL5 lead its FindAllMarkers list|Plasma cells
g|Plasma cells|PlasmaK|Kappa plasma cells|Plasma cell|the kappa light chain IGKC is highest here (above cluster a), with IGKV4-1, IGHV1-69, IGHG1/2 and JCHAIN among its FindAllMarkers genes|Plasma cells
n|VSMC-derived KRT18+ stressed cells|KRT18+|KRT18+ dedifferentiated VSMCs||it holds 1,041 significant FindAllMarkers genes, led by MED15, AC024901.1-1, KRT18, CKS1B, CTBP2 and NUP50, with AC024901.1-2, AC024901.1-3 and AC005332.9 also among its unique genes; its unique genes (CXADR, PSPH, MED27, TDG, FKBP6, BDH2, ARPC1A, SCD, CDC26, DPPA3, TACR3) are those of the KRT18+ stressed cells of the separate Control and AAA runs, while markers of many canonical lists are only slightly raised and none dominates. Named as VSMC-derived, dedifferentiated (KRT18+) cells, it is a cell type of its own: it is never pooled with the SMC clusters (SMC1, SMC2) and is compared only with KRT18+ cells|KRT18+ dedifferentiated VSMCs
b|Low-quality cells|LQ1|Low-quality cells 1||small dots of scattered endothelial and mural genes (CLDN5, NOTCH4, CLEC14A, RGS6) without a dominant list; one significant FindAllMarkers gene|Not compared (low quality)
e|Low-quality cells|LQ2|Low-quality cells 2||small dots of scattered genes of unrelated lists (HIGD1B, ERG, AVPR1A); seven significant FindAllMarkers genes (EXOSC5, TP73, COL24A1 among them)|Not compared (low quality)
h|Low-quality cells|LQ3|Low-quality cells 3||small dots of scattered genes of unrelated lists (COX4I2, SLC2A4, LIFR, RAMP3); no significant FindAllMarkers gene|Not compared (low quality)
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
## genes plotted: the first n_unique_plot unique genes by pct.1 (the lncRNAs of interest get their own block)
uniq_plot <- uniq[!gene %in% lnc_genes][, .SD[seq_len(min(.N, n_unique_plot))], by = cluster]
lnc_clusters <- unique(uniq[gene %in% lnc_genes, cluster])        # clusters whose unique list holds one of the lncRNAs
lnc_show_clusters <- union(lnc_clusters, ct_spec[code %in% lnc_show_codes, cluster])   # + the contractile and synthetic SMCs

## ---- ct-table1
## D. Table 1: the genes of each cluster
none_fam <- "none (no gene significant uniquely in this cluster)"
canon_of <- function(k) {
  ml <- ct_spec[cluster == k, marker_list]
  if (ml == "") return(character(0))
  sel[cluster == k & cell_type == ml, gene]                        # highest to lowest expression
}
table1 <- rbindlist(lapply(lv_abc, function(k) {
  cg <- canon_of(k); ug <- uniq[cluster == k, gene]; pg <- uniq_plot[cluster == k, gene]
  data.table(Cluster = k,
             `Selected Canonical markers in each cluster from predefined list of canonical markers for plotting` =
               if (length(cg)) paste(cg, collapse = ", ") else "none (no canonical list is expressed specifically in this cluster)",
             `Specifically expressed genes in each cluster among the top-N genes, ranked pct.1 (FindAllMarkers)` =
               if (length(ug)) paste(ug, collapse = ", ") else none_fam,
             `Selected Specifically expressed genes in each cluster among the top-N genes, ranked pct.1 (FindAllMarkers) for plotting (top 20)` =
               if (length(pg)) paste(pg, collapse = ", ") else "none")
}))
setnames(table1, 3:4, sub("top-N", paste0("top-", top_n_unique), names(table1)[3:4]))

## ---- ct-table2
table2 <- ct_spec[order(cluster), .(Cluster = cluster, `Cell type (full)` = cell_type, `Cell type (code)` = code, `Cell State` = cell_state,
                                    `Cell state (matched)` = matched_state)]   # matched: the same name as in the separate runs = the same state

## ---- ct-plots
## =============================================================================
## E. plots and Excel (this script only; the page shows the files). Celltyping_results is emptied first (00_cache kept).
## =============================================================================
suppressPackageStartupMessages(library(openxlsx))
dir.create(ct_dir, recursive = TRUE, showWarnings = FALSE)
old <- setdiff(list.files(ct_dir, all.files = FALSE, no.. = TRUE), "00_cache")
unlink(file.path(ct_dir, old), recursive = TRUE)
message("Celltyping_results emptied (00_cache kept): ", ct_dir)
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

map_one <- function(d, cols, labs, title, f, equal) {             # all clusters, names in the legend only
  set.seed(42); d <- d[sample(.N)]
  n_k <- d[, .N, by = lab]
  p <- ggplot(d, aes(x, y, colour = factor(lab, levels = labs))) +
    geom_point(size = pt_of(nrow(d)), alpha = 0.7, stroke = 0, shape = 16) +
    scale_colour_manual(values = cols, labels = sprintf("%s  (n = %s)", labs, fmt(n_k$N[match(labs, n_k$lab)])), name = NULL, drop = FALSE) +
    guides(colour = guide_legend(override.aes = list(size = 4, alpha = 1))) + labs(title = title) + theme_map()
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

## ---- genes of each dot plot: canonical genes expressed | findallmarkers unique genes | lncRNAs
lnc_on_panel <- intersect(lnc_genes, rownames(mexp))
layout_cluster <- function(k, with_unique = TRUE) {
  cg <- intersect(canon_of(k), rownames(mexp))
  ug <- if (with_unique) intersect(uniq_plot[cluster == k, gene], rownames(mexp)) else character(0)
  lg <- if (with_unique && k %in% lnc_show_clusters) lnc_on_panel else character(0)   # lncRNA block: SMC1, SMC2 and clusters with a unique lncRNA
  rbind(if (length(cg)) data.table(gene = cg, block = "canonical genes expressed", owner = k),
        if (length(ug)) data.table(gene = setdiff(ug, cg), block = "findallmarkers unique genes", owner = k),
        if (length(lg)) data.table(gene = setdiff(lg, c(cg, ug)), block = "lncRNAs", owner = k))
}
dot_plot <- function(L, labs_of, cap, title, sub, f, header = c("block", "block_owner")) {
  header <- match.arg(header)
  if (is.null(L) || !nrow(L)) return(invisible(NULL))
  L <- L[!duplicated(gene)]                                         # a gene is shown once, in its first block
  L[, x := seq_len(.N)]
  rows <- rev(ord)                                                  # first cluster of ct_spec at the top
  pd <- merge(L[, .(x, gene)], dd_long, by = "gene", allow.cartesian = TRUE)
  pd[, `:=`(row = factor(labs_of[cluster], levels = labs_of[rows]), size = pmin(pct, cap), colz = pmax(pmin(z, 2.5), -2.5))]
  K <- length(rows)
  key_run <- if (header == "block") L$block else paste(L$block, L$owner)
  r <- rle(key_run); e <- cumsum(r$lengths); s <- e - r$lengths + 1
  hdr <- data.table(x = (s + e) / 2, lab = if (header == "block") L$block[s] else labs_of[L$owner[s]])
  rb <- rle(L$block); eb <- cumsum(rb$lengths); sb <- eb - rb$lengths + 1
  hdr_b <- data.table(x = (sb + eb) / 2, lab = rb$values)             # block names (2nd line, all-in-one plots)
  blk_change <- which(head(L$block, -1) != tail(L$block, -1)) + 0.5
  own_change <- if (header == "block_owner") setdiff(which(head(key_run, -1) != tail(key_run, -1)) + 0.5, blk_change) else numeric(0)
  p <- ggplot(pd, aes(x, row)) +
    geom_point(aes(size = size, colour = colz)) +
    scale_radius(range = c(0, 6), limits = c(0, cap), name = paste0("Percent expressed\n(>= ", cap, "% = max size)")) +
    scale_colour_gradient2(low = "#2166AC", mid = "#D9D9D9", high = "#B2182B", midpoint = 0, limits = c(-2.5, 2.5),
                           name = "Average expression\n(scaled z, per gene)") +
    scale_x_continuous(breaks = L$x, labels = L$gene, expand = expansion(add = 0.6)) +
    annotate("text", x = hdr$x, y = K + 0.9, label = hdr$lab, fontface = "bold", size = 3.4, vjust = 0) +
    (if (header == "block_owner") annotate("text", x = hdr_b$x, y = K + 1.8, label = hdr_b$lab, fontface = "bold", size = 4.2, vjust = 0)) +
    coord_cartesian(ylim = c(0.5, K + if (header == "block_owner") 2.6 else 1.7), clip = "off") +
    labs(title = title, subtitle = sub, x = NULL, y = NULL) + theme_classic(base_size = 12) +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 9), axis.text.y = element_text(face = "bold"),
          plot.title = element_text(face = "bold"), legend.title = element_text(face = "bold"), plot.margin = margin(25, 10, 10, 10))
  if (length(blk_change)) p <- p + geom_vline(xintercept = blk_change, linetype = "dashed", colour = "black", linewidth = 0.7)
  if (length(own_change)) p <- p + geom_vline(xintercept = own_change, linetype = "dotted", colour = "grey50", linewidth = 0.4)
  save_tiff(p, f, max(11, 0.24 * nrow(L) + 6), max(5.5, 0.38 * K + 3.5))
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
  save_tiff(p, f, max(7.5, 0.45 * ncol(z) + 4.5), min(45, max(6, 0.11 * nrow(L) + 3)))
}

## ---- all plots, labelled by cell type (code) and by cell state
plotted <- list()
for (v in names(versions)) {
  V <- versions[[v]]; labs_of <- V$lab; labs <- unname(labs_of[ord]); vdir <- file.path(ct_dir, V$dir)
  cols <- setNames(unname(cl_cols[ord]), labs)
  tag <- paste0(study, " | labelled by ", V$name)
  message("\n---- ", V$dir)
  for (mp in names(maps)) {                                         # flightpath, log-likelihood UMAP, tissue
    d <- copy(maps[[mp]])[, lab := unname(labs_of[cluster])]
    eq <- mp == "Tissue_xy"; sub <- c(Flightpath = "01_flightpath", UMAP_InSituType_logliks = "03_UMAP_InSituType_logliks", Tissue_xy = "02_xy")[[mp]]
    nm <- c(Flightpath = "flightpath", UMAP_InSituType_logliks = "UMAP of InSituType log-likelihoods", Tissue_xy = "tissue (x-y)")[[mp]]
    map_one(d, cols, labs, paste0(tag, "\n", nm, ": all clusters"), file.path(vdir, sub, paste0("A_all_clusters_", mp, ".tiff")), eq)
    map_grid(d, cols, labs, paste0(tag, "\n", nm, ": one panel per cluster"), file.path(vdir, sub, paste0("B_grid_", mp, ".tiff")), eq)
  }
  if (!is.na(sec_c)) for (s in sort(unique(as.character(cells[[sec_c]])))) {   # each tissue section on its own
    d <- cells[get(sec_c) == s, .(x = x_plot, y = y_plot, lab = unname(labs_of[cluster]))]
    map_one(d, cols, labs, paste0(tag, "\ntissue section ", s), file.path(vdir, "02_xy", "per_section", paste0("xy_section_", safe_name(s), ".tiff")), TRUE)
  }
  ## heatmaps of all clusters
  Lc <- rbindlist(lapply(ord, layout_cluster, with_unique = FALSE))
  Lu <- uniq_plot[cluster %in% ord & gene %in% rownames(mexp), .(gene, block = "findallmarkers unique genes", owner = cluster)][order(match(owner, ord))]
  heat_plot(Lc, labs_of, paste0(tag, "\nall clusters: canonical genes expressed (z-score per gene)"),
            file.path(vdir, "06_heatmaps", "all_clusters", "Heatmap_all_clusters_canonical_only.tiff"))
  heat_plot(rbind(Lc, Lu), labs_of, paste0(tag, "\nall clusters: canonical genes expressed, then findallmarkers unique genes (z-score per gene)"),
            file.path(vdir, "06_heatmaps", "all_clusters", "Heatmap_all_clusters_canonical_then_unique.tiff"))
  ## dot plots: one per cluster, then all clusters in one, at every cap
  for (cap in caps_ct) {
    root <- file.path(vdir, paste0("dotplot_", cap, "pct"))          # renamed to dotplot_<cap>% at the end ('%' is a format sign for tiff())
    for (j in seq_along(ord)) {
      k <- ord[j]; L <- layout_cluster(k)
      if (is.null(L) || !nrow(L)) { message("no genes to plot for cluster ", k); next }
      dot_plot(L, labs_of, cap, paste0(tag, "\n", labs_of[[k]], " (cluster ", k, ") - dot size cap ", cap, "%"),
               paste0(sum(L$block == "canonical genes expressed"), " canonical genes expressed | ",
                      sum(L$block == "findallmarkers unique genes"), " findallmarkers unique genes (top ", n_unique_plot, " by pct.1, top-", top_n_unique, ")",
                      if (any(L$block == "lncRNAs")) " | lncRNAs" else ""),
               file.path(root, "01_per_cluster", sprintf("%02d_%s.tiff", j, safe_name(labs_of[[k]]))))
      if (cap == caps_ct[1] && v == "celltype") plotted[[paste("cluster", k)]] <- data.table(plot = paste0("01_per_cluster: ", labs_of[[k]]), position = seq_len(nrow(L)), L)
    }
    L_all_c <- rbindlist(lapply(ord, layout_cluster, with_unique = FALSE))
    L_all_cu <- rbind(L_all_c, Lu)
    dot_plot(L_all_c, labs_of, cap, paste0(tag, "\nall canonical genes expressed - dot size cap ", cap, "%"),
             "canonical genes expressed in each cluster, cluster by cluster", file.path(root, "03_all_canonical_only.tiff"), "block_owner")
    dot_plot(L_all_cu, labs_of, cap, paste0(tag, "\nall canonical genes expressed, then all findallmarkers unique genes - dot size cap ", cap, "%"),
             "dashed line: canonical genes expressed | findallmarkers unique genes; dotted lines separate the clusters",
             file.path(root, "04_all_canonical_then_all_unique.tiff"), "block_owner")
    if (v == "celltype" && cap == caps_ct[1]) {
      plotted[["all_canonical_only"]] <- data.table(plot = "03_all_canonical_only", position = seq_len(nrow(L_all_c)), L_all_c)
      plotted[["all_canonical_then_all_unique"]] <- data.table(plot = "04_all_canonical_then_all_unique", position = seq_len(nrow(L_all_cu)), L_all_cu)
    }
    to <- file.path(vdir, paste0("dotplot_", cap, "%")); unlink(to, recursive = TRUE)
    if (!file.rename(root, to)) message("could not rename ", root)
    message(V$dir, ": dot plots at cap ", cap, "% done")
  }
  fwrite(data.table(cluster = ord, label = labs, colour = unname(cl_cols[ord])), file.path(vdir, "cluster_colours_used.csv"))
  fwrite(cells[, .(cell_id, cluster, label = unname(labs_of[cluster]))], file.path(vdir, "cells_labelled.csv"))
}

## ---- reading plots: every marker expressed in a cluster, from all 17 lists, one dot plot per cluster (cluster letters)
for (k in lv_abc) {
  s <- sel[cluster == k]; if (!nrow(s)) next
  s <- s[!duplicated(gene)][, .(gene, block = cell_type, owner = k)]
  pd <- merge(s[, .(x = seq_len(.N), gene, block)], dv[!duplicated(paste(gene, cluster))], by = "gene", allow.cartesian = TRUE)
  K <- length(lv_abc)
  r <- rle(s$block); e <- cumsum(r$lengths); st <- e - r$lengths + 1
  p <- ggplot(pd, aes(x, factor(cluster, levels = rev(lv_abc)))) +
    geom_point(aes(size = pmin(pct, ct_cap_read), colour = pmax(pmin(z, 2.5), -2.5))) +
    scale_radius(range = c(0, 6), limits = c(0, ct_cap_read), name = paste0("Percent expressed\n(>= ", ct_cap_read, "% = max size)")) +
    scale_colour_gradient2(low = "#2166AC", mid = "#D9D9D9", high = "#B2182B", midpoint = 0, limits = c(-2.5, 2.5), name = "Average expression\n(scaled z, per gene)") +
    scale_x_continuous(breaks = seq_len(nrow(s)), labels = s$gene, expand = expansion(add = 0.6)) +
    annotate("text", x = (st + e) / 2, y = K + 0.9, label = r$values, fontface = "bold", size = 3.2, vjust = 0) +
    geom_vline(xintercept = head(e, -1) + 0.5, linetype = "dashed", linewidth = 0.5) +
    coord_cartesian(ylim = c(0.5, K + 1.7), clip = "off") +
    labs(title = paste0(study, ": cluster ", k, " - every canonical marker expressed here (z >= ", z_min, ", >= ", pct_min, "% of cells)"),
         subtitle = "markers grouped by cell-type list, highest first within each list", x = NULL, y = "InSituType cluster") +
    theme_classic(base_size = 12) +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 9), axis.text.y = element_text(face = "bold"),
          plot.title = element_text(face = "bold"), plot.margin = margin(25, 10, 10, 10))
  save_tiff(p, file.path(ct_dir, "labelled_by_cluster", "00_reading_each_cluster", paste0("cluster_", k, ".tiff")),
            max(8, 0.24 * nrow(s) + 6), max(5, 0.38 * K + 3))
}

## ---- ct-excel
label_check <- merge(sel, ct_spec[, .(cluster, code, marker_list)], by = "cluster")[cell_type == marker_list,
               .(cluster, code, cell_type, gene, z, pct, highest_in, highest_here)]
fwrite(label_check, file.path(ct_dir, "label_check_canonical_reddest.csv"))
final_tab <- merge(table2, table1, by = "Cluster")
fwrite(final_tab, file.path(ct_dir, "Final_table.csv"))
fwrite(table1, file.path(ct_dir, "Table1_markers_per_cluster.csv")); fwrite(table2, file.path(ct_dir, "Table2_cell_types.csv"))
fwrite(evidence, file.path(ct_dir, "checks", "naming_evidence_per_cluster.csv"))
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
