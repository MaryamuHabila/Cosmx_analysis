## =============================================================================
## Combined_TAA_minus_sec01_Control_TAA_and_AAA_Script4_Unsupervised_InSituType_200counts_Dec27.R - ONE unsupervised InSituType clustering of
##   Control, TAA (section S1_sec01 left out) and AAA TOGETHER (one combined object, clustered once), then the cell typing
## =============================================================================
## All R code of the workbook page "Combined_TAA_minus_sec01_Control_TAA_and_AAA_04_unsupervised_insitutype_Dec27.qmd".
## Made from Combined_TAA_minus_sec01_Control_TAA_and_AAA_Script4_Unsupervised_InSituType_200counts_Dec27.R (27 Dec 2026): the same code
## for the combined run WITHOUT TAA section S1_sec01 (the high-transcript section): 7 Control, 5 TAA and 6 AAA sections.
## It reads the FINISHED combined run (use_existing_run = TRUE, n_dir_use = N14: InSituType is NOT started again and
## nothing in the results folder is moved), followed by the cell typing.
## What differs from the Dec23 script:
##   - res_dir: /Volumes/Untitled 2/Celltyping_Dec/Combined_TAA_minuse_sec01_combined_control_TAA_and_AAA;
##   - studies$drop_sections: S1_sec01 is left out of the TAA object in STEP 1, so the combined object holds 18 sections
##     (expected_sections = 7, 5, 6), as in the finished run;
##   - the clustering script and a Python are only looked for when the clustering is run (not with use_existing_run);
##   - ct_hand_text and ct_spec: read on the dot plots of THIS run (see ct-hand and ct-spec).
##
## THIS IS THE COMBINED RESULT OF THE THREE SLIDES. The cells of Control, TAA and AAA were joined into ONE object and
## clustered ONCE, so the 14 clusters are shared by the three slides: a cluster holds cells of every slide, and its cell
## type is one name for all of them. It is not the three runs put side by side.
##
## STEP 1  joins the three QC-filtered objects, one per slide, into ONE COMBINED OBJECT (skipped when it is up to date):
##           Control  QC03_04_05_06_07_08_minus_one_09_200counts    (QC 03 < 200 transcripts, QC 08 log2(SBR) < -1), 7 sections
##           TAA      QC03_04_05_06_07_08_09_200counts              (QC 03 < 200 transcripts, QC 08 log2(SBR) < 0), 6 sections,
##                    of which S1_sec01 is LEFT OUT here -> 5 sections
##           AAA      QC03_04_05_06_07_08_09_200counts              (QC 03 < 200 transcripts, QC 08 log2(SBR) < 0), 6 sections
##         The paths come from config_Control.yaml, config_TAA.yaml, config_AAA.yaml (paths: qc_counts_dir), as on the
##         Quality control pages. Saved as 00_combined_object/<run_name>.RDS in the results folder.
## STEP 2  the unsupervised InSituType clustering of all cells of the three slides together (Python script; hours).
##         Here use_existing_run = TRUE: the finished run is read, nothing is clustered again.
## STEP 3  prints the tables of the page and writes its maps, heatmaps and tables to N14/09_R_simplified_heatmaps_and_tables/.
## STEP 4  CELL TYPING of the 14 shared clusters:
##   - the markers expressed in each cluster: smooth muscle, endothelial and fibroblast markers read on this run's dot
##     plots with the eye of the TAA set 2 selection (ct_hand), the other 14 lists read by the same rule, calibrated on
##     that selection;
##   - the markers of each cluster arranged by dot size, then by redness;
##   - the name of each cluster (ct_spec) from the list with the most, largest and reddest specific markers;
##   - the unique genes of each cluster (FindAllMarkers, ranked by pct.1; top N chosen to keep the lncRNA probes together);
##   - tables, workbook, maps, heatmaps and dot plots labelled by cell type and by cell subtype (300 dpi);
##   - the cells of Control, of TAA and of AAA in each cell type and cell subtype.
## Results folder:      /Volumes/Untitled 2/Celltyping_Dec/Combined_TAA_minuse_sec01_combined_control_TAA_and_AAA
## Cell-typing results: /Volumes/Untitled 2/Celltyping_Dec/Combined_TAA_minuse_sec01_combined_control_TAA_and_AAA/N14/Chapter_Results
## Pages and scripts:   /Users/maryamuhabilausman/Desktop/ST_Quato/Combined/Quarto_TAA_set2_minus_high_transcript_AAA_Control
## Methods: Danaher P et al. (2022) Insitutype: likelihood-based cell typing for single cell spatial
##   transcriptomics. bioRxiv doi:10.1101/2022.10.19.512902; https://github.com/Nanostring-Biostats/InSituType
## RUN: step by step (Cmd+Enter), or  source("Combined_TAA_minus_sec01_Control_TAA_and_AAA_Script4_Unsupervised_InSituType_200counts_Dec27.R", echo = TRUE)
## =============================================================================

## ---- setup
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(yaml) })

## ---- the run: three QC-filtered objects (one per slide) joined into ONE object, then clustered once
run_name   <- "Minus_sec01_TAA_Combined_Control_TAA_and_AAA"                      # name of this run, of its workbook page and of the combined object
study      <- run_name                       # used in plot titles and figure folders
study_long <- "three aortic tissues (Control, TAA without section S1_sec01, and AAA)"
qc_n       <- 200                                  # QC 03 threshold of all inputs (transcripts per cell)
res_dir    <- "/Volumes/Untitled 2/Celltyping_Dec/Combined_TAA_minuse_sec01_combined_control_TAA_and_AAA"   # <- change here: results folder of this combined run
studies <- data.table(
  study   = c("Control", "TAA", "AAA"),
  tissue  = c("Non-diseased supra-infrarenal abdominal aorta", "Thoracic aortic aneurysm (TAA), section S1_sec01 left out", "Abdominal aortic aneurysm (AAA)"),
  config  = c("/Users/maryamuhabilausman/Desktop/Cosmx_analysis/Unsupervised_clustering_latest/Control/config_Control.yaml",
              "/Users/maryamuhabilausman/Desktop/Cosmx_analysis/Scripts_TAA_Final_Dec_2026/config_TAA.yaml",
              "/Users/maryamuhabilausman/Desktop/Cosmx_analysis/Unsupervised_clustering_latest/AAA/config_AAA.yaml"),   # <- change here
  expected_sections = c(7, 5, 6),        # tissue sections each slide must hold (checked after STEP 1)
  drop_sections = c("", "S1_sec01", ""), # sections left out of a slide in STEP 1 (TAA: the high-transcript section)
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
n_dir_use  <- file.path(res_dir, "N14")   # <- the finished combined run used here (N14): read only; "" = the number chosen by the run
py_dir     <- "/Users/maryamuhabilausman/Desktop/Cosmx_analysis/Unsupervised_clustering_latest/terminal/Dec14_2026"   # <- change here: folder of the clustering script
py_file    <- file.path(py_dir, "unsupervised_insitutype_combined_Control_TAA_and_AAA_200counts_allgenes.py")   # the clustering script (Python)
n_candidates <- c(14, 15, 16, 17, 18, 20, 22, 24)   # candidate numbers of clusters (the run chooses among them)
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
if (!need_comb && !setequal(fread(comb_csv[1])$input_file, studies$in_file)) {   # made from other input files: made again
  message("the combined object was made from other input files - it is made again")
  need_comb <- TRUE
}
if (!need_comb) {                                                         # made with other sections left out: made again
  old_drop <- fread(comb_csv[1], colClasses = "character")
  old_drop <- if ("sections_left_out" %in% names(old_drop)) setNames(old_drop$sections_left_out, old_drop$study) else NULL
  old_drop[is.na(old_drop)] <- ""
  if (is.null(old_drop) || !identical(unname(old_drop[studies$study]), studies$drop_sections)) {
    message("the combined object was made with other sections left out - it is made again")
    need_comb <- TRUE
  }
}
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
    drop <- strsplit(studies$drop_sections[i], "[,[:space:]]+")[[1]]; drop <- drop[nzchar(drop)]
    if (length(drop)) {                                                    # sections left out of this slide (TAA: S1_sec01)
      sec_v <- as.character(md$section_id)
      if (length(setdiff(drop, sec_v))) stop("section(s) to leave out not found in ", s, ": ", paste(setdiff(drop, sec_v), collapse = ", "),
                                             "\nsections of this object: ", paste(unique(sec_v), collapse = ", "))
      keep <- !(sec_v %in% drop)
      message(s, ": ", paste(drop, collapse = ", "), " left out (", fmt(sum(!keep)), " cells); ", fmt(sum(keep)), " cells kept")
      md  <- md[keep, , drop = FALSE]
      cnt <- lapply(cnt, function(m) m[, keep, drop = FALSE])
    }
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
                            sections_left_out = drop_sections,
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
                                                           nrow(sections_tab), " tissue sections of ", nrow(studies), " slides"))
  ggsave(file.path(comb_dir, "00_cells_per_section.png"), p_sec, width = 12, height = 5.5, dpi = dpi, bg = "white")
  rm(parts, obj, cnt_all, md_all); invisible(gc())
}

## ---- check: every slide holds the tissue sections expected (BEFORE the clustering starts or earlier results are replaced)
sec_chk <- merge(studies[, .(study, expected_sections, in_file)], fread(comb_csv[1])[, .(study, tissue_sections)], by = "study", sort = FALSE)
print(sec_chk[, .(study, tissue_sections, expected_sections)])
if (any(sec_chk$tissue_sections != sec_chk$expected_sections))
  stop("tissue sections differ from those expected: ",
       paste(sec_chk[tissue_sections != expected_sections, sprintf("%s holds %d (expected %d): %s", study, tissue_sections, expected_sections, in_file)], collapse = "; "),
       "\nCheck paths: qc_counts_dir in the config of that slide. The clustering was NOT started and nothing was replaced.")
message("every slide holds its expected tissue sections (", sum(sec_chk$tissue_sections), " in total)")

## =============================================================================
## STEP 2: RUN THE CLUSTERING ONCE, ON ALL CELLS OF THE THREE SLIDES
## (this script only; the workbook page reads the results)
## =============================================================================
## The results folder is REPLACED when it was made from other input objects, another clustering script or other
## candidate numbers: everything in it except 00_combined_object/ is moved to res_dir/_archive_<date>/ (nothing is
## deleted), then the clustering is run again. A finished run made from the same inputs, script and settings is not run
## again (force_rerun <- TRUE runs it again anyway); an interrupted run is resumed.
force_rerun      <- FALSE   # <- TRUE: replace the results and run the clustering again, even if it is finished
use_existing_run <- TRUE    # <- TRUE: never cluster; use the finished run in res_dir as it is (whatever RUN_INPUT.txt says)
python_bin       <- ""      # <- leave "" to search; or give the Python that has the packages, e.g. "/opt/anaconda3/bin/python3"

run_clustering <- !use_existing_run || force_rerun                # the clustering script and a Python are needed only then
if (run_clustering) stopifnot("clustering script not found - check py_dir / py_file" = file.exists(py_file))
message("clustering script: ", py_file, if (!file.exists(py_file)) "  (not found; not needed with use_existing_run = TRUE)" else "")
message("results:           ", res_dir)

## a Python that can run the clustering script
py_ok <- function(p) {
  if (!nzchar(p) || !file.exists(p)) return(FALSE)
  r <- suppressWarnings(system2(p, c("-c", shQuote("import numpy, scipy, pandas, sklearn, matplotlib, umap")),
                                stdout = FALSE, stderr = FALSE))
  identical(as.integer(r), 0L)
}
if (!run_clustering) {
  message("python:            not needed (use_existing_run = TRUE)")
} else if (!nzchar(python_bin)) {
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
if (run_clustering) message("python:            ", python_bin)

## what the results are made from: the input objects (path, size, date), the clustering script and its settings
stamp_file <- file.path(res_dir, "RUN_INPUT.txt")
done_file  <- file.path(res_dir, "RUN_COMPLETE.txt")
in_info    <- file.info(studies$in_file)
stamp_now  <- c(paste(studies$study, normalizePath(studies$in_file), format(in_info$size, scientific = FALSE),
                      format(in_info$mtime, "%Y-%m-%d %H:%M:%S"), sep = " | "),
                if (file.exists(py_file)) paste0("script: ", normalizePath(py_file), " | md5 ", unname(tools::md5sum(py_file))) else
                  paste0("script: ", py_file, " | not found"),
                paste0("n_candidates: ", paste(n_candidates, collapse = ",")),
                paste0("expected_sections: ", sum(studies$expected_sections)),
                paste0("sections_left_out: ", paste(studies$study, studies$drop_sections, sep = "=", collapse = "; ")))
run_dirs   <- grep("^N[0-9]+$", basename(list.dirs(res_dir, recursive = FALSE)), value = TRUE)
finished   <- any(file.exists(file.path(res_dir, run_dirs, "cells_cluster.csv")))
same_input <- file.exists(stamp_file) && identical(readLines(stamp_file), stamp_now)
if (use_existing_run && !force_rerun) {
  if (!finished) stop("use_existing_run = TRUE but there is no finished clustering (N<n>/cells_cluster.csv) in ", res_dir,
                      " - nothing was run")
  if (!same_input) message("NOTE: the finished run in res_dir was not made from these inputs, script and settings (RUN_INPUT.txt); ",
                           "it is used anyway (use_existing_run = TRUE)")
  if (!file.exists(done_file))
    writeLines(c(format(Sys.time(), "%Y-%m-%d %H:%M"), "existing run used as it is (use_existing_run = TRUE)"), done_file)
} else if (same_input && file.exists(done_file) && !force_rerun) {
  message("the clustering of these three objects is already finished (", readLines(done_file)[1], ") - not run again")
} else {
  ## results of other inputs, script or settings (or force_rerun): moved to _archive_<date>, nothing deleted
  if (dir.exists(res_dir) && (force_rerun || !same_input)) {
    old <- setdiff(list.files(res_dir), c(basename(comb_dir), grep("^_archive_", list.files(res_dir), value = TRUE)))
    if (length(old)) {
      arch <- file.path(res_dir, paste0("_archive_", format(Sys.time(), "%Y%m%d_%H%M%S"))); dir.create(arch)
      for (f in old) stopifnot(file.rename(file.path(res_dir, f), file.path(arch, f)))
      message(if (force_rerun) "force_rerun = TRUE" else "the results folder was not made from these inputs, script and settings",
              ": its earlier results were moved to ", arch, " (nothing deleted; 00_combined_object kept)")
    }
  }
  dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(stamp_now, stamp_file)
  unlink(done_file)
  log_file <- file.path(res_dir, "run_log.txt")
  ## the QC-filtered objects go to the clustering script with their slide names (Control=..., TAA=..., AAA=...),
  ## which joins them into one table of cells before clustering (checked against the combined object afterwards)
  help_txt <- suppressWarnings(system2(python_bin, c(shQuote(py_file), "--help"), stdout = TRUE, stderr = TRUE))
  one_flag <- any(grepl("--input\\s+\\S+\\s+\\[\\S+\\s+\\.\\.\\.\\]", help_txt))     # --input A B C  (else --input A --input B ...)
  inp      <- shQuote(paste0(studies$study, "=", normalizePath(studies$in_file)))
  in_args  <- if (one_flag) c("--input", inp) else as.vector(rbind("--input", inp))
  args <- c(shQuote(py_file), in_args, "--output", shQuote(res_dir), "--rscript", shQuote(file.path(R.home("bin"), "Rscript")),
            "--n-candidates", paste(n_candidates, collapse = ","), "--expected-sections", sum(studies$expected_sections))
  keep_awake <- if (nzchar(Sys.which("caffeinate"))) "caffeinate -i" else ""    # macOS: the computer does not sleep during the run
  message("starting the clustering of the three slides together (this takes hours; messages also go to ", log_file, ") ...")
  cmd <- paste(keep_awake, shQuote(python_bin), "-u", paste(args, collapse = " "), "2>&1 | tee -a", shQuote(log_file),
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
stopifnot("no finished clustering in res_dir - run the R script Combined_TAA_minus_sec01_Control_TAA_and_AAA_Script4_Unsupervised_InSituType_200counts_Dec27.R first" =
            file.exists(file.path(res_dir, "RUN_COMPLETE.txt")))
ev_dir <- file.path(res_dir, "00_choose_n_evidence")
chosen_f <- file.path(ev_dir, "chosen_n_report.txt")
n_used <- if (nzchar(n_dir_use)) {                              # the finished run named at the top (N14)
  as.integer(sub("^N", "", basename(n_dir_use)))
} else if (file.exists(chosen_f)) {                             # number of clusters chosen by the run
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




## #############################################################################
## CELL TYPING: naming the clusters of the finished run (InSituType is NOT run again)
## #############################################################################
## Reads the outputs of the ONE combined clustering of Control, TAA and AAA (n_dir = N14) and writes everything to
## n_dir/Chapter_Results/ (300 dpi). The clusters are shared by the three slides; the cell types are given per slide too.
##   Step 1  the markers expressed in each cluster, list by list: smooth muscle, endothelial and fibroblast markers as
##           selected by eye on the dot plots (ct_hand), then the other 14 lists by the same reading, written as a rule
##   Step 2  the markers of every cluster arranged as they are read: largest dots first, then the next dot size, and within
##           each dot size from the reddest to the least red
##   Step 3  the name of each cluster from the list with the most, largest and reddest specific markers (ct_spec)
##   Step 4  the unique genes of each cluster (FindAllMarkers, ranked by pct.1, top N chosen to keep the lncRNA probes)
##   Step 5  tables, workbook, and every map, heatmap and dot plot labelled by cell type and by cell subtype
##   Step 6  the cells of Control, of TAA and of AAA in each cell type and cell subtype
## Packages: data.table, ggplot2, openxlsx

## ---- ct-settings
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(openxlsx) })
ct_dir       <- file.path(n_dir, "Chapter_Results")                    # all cell-typing results (N14/Chapter_Results)
ct_cap_read  <- 18                                                      # dot-plot values read (z and % are the same at every cap)
size_breaks  <- ct_cap_read * c(1, 0.75, 0.5, 0.25)                     # dot-size classes of the legend: 18, 13.5, 9, 4.5 %
topn_sweep   <- c(5, 7, 10, 50, 100, 150, 200, 250, 300, 350)           # top-N values tested for the unique genes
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
## cells and fibroblasts, with the eye of the TAA set 2 selection (TAA Script4, ct_hand_text): a marker is kept in a
## cluster where its dot is red, of visible size and among the reddest clusters for the gene. Written as numbers, that
## eye is z >= 0.74, detected in >= 4.4 % of the cluster's cells and rank <= 4 among the 14 clusters (the 10th, 10th and
## 90th percentiles of the TAA selection; this reproduces 80 % of the TAA selection). Every list was then checked by eye
## on the plots. Genes are in the order of the marker list. These genes are used exactly as written.
ct_hand_text <- list(
  `Smooth muscle` = list(
    a = "ITGA8, RAMP1, KALRN, LMO7, ST6GAL2, CDH13, MYO1D, FBXO32, BMPR1B, SGCB, TNFRSF12A, CD151, EXT1, MYEF2, TAGLN, ACTA2, MYH11, MYL9, SYNPO2, TPM2, CARMN, ACTG2, RGS5, SORBS1, RCAN2, TPM1, FLNA, ENAH, DMD, NTRK3, MSRB3, NDUFA4L2, FHL1, ITGB1, PDGFA, C11orf96, HEY2, PPP1R12B, PDE5A, TEAD3, ADIRF, ITGA1, VCL, HCFC1R1, CRIP1, COL4A1",
    b = "CAP2, MORF4L2",
    c = "DES, RAMP1, HCFC1R1",
    d = "SYNPO2, ANGPT1, ID4",
    e = "ITGA3, MYH11, SYNPO2, MSRB3, SORT1, RYR2, PDE1A, CACNA1C",
    f = "KALRN, GFPT1, CFL2, ITGA3, EDIL3, ANGPT1, FHL1, CAP2, PPP1R12B",
    g = "CLIC4, CARMN, HEY2",
    h = "SLC22A3, BMPR1B, THRB, GFPT1, SORT1, ITGB1, PRKG1, CSPG4, PDE5A, COL4A1, MORF4L2",
    i = "FEZ1, CD151, GLDN, RCAN2, EDIL3, SORT1, PDE5A, CACNA1C, ITGA1, HCFC1R1, SLC25A4",
    j = "MYO1D, FEZ1, CFL2, ACTG2, NDUFA4L2, SORT1, ITGB1, PRKG1",
    k = "BMPR1B, PDE3A, PDE1A",
    l = "SGCB, CLIC4, TNFRSF12A, THRB, GFPT1, PDE3A, PRKG1, C11orf96, HEY2, PDE5A",
    m = "HSPA2, BMPR1B, INHBA, TNFRSF12A, CD151, PFKM, SYNPO2, RGS5, SORBS1, NTRK3, PDGFA, PDE1A, CAP2, YAP1, COL4A1",
    n = "TRAK2, TNFRSF11B, INHBA, MYL9, CARMN, ACTG2, DMD, ITGB1, RYR2, ID4, CACNA1C, SLC25A4"),
  Endothelial = list(
    a = "DOCK9, PTPRM, PLPP1, HSPG2, ID1, EPAS1",
    b = "F8, RASGRF2",
    c = "CLDN5, SOX17, HEY1",
    d = "PECAM1, ACKR1, CLEC14A, TIE1, ADGRL4, F8, EPB41L4A, ITGA6, TNFRSF10D, TCF4, RAPGEF4, IFI27, RAPGEF3, TSPAN7, OLFM1",
    e = "EMCN, PLVAP, TEK, HEY1, HEG1, GPM6A, ITGB4, PLPP1, ITGA6, TNFRSF10D, CCL14, DIPK2B, IFI27",
    f = "PECAM1, MMRN1, CLEC14A, NOS3, ERG, TFF3, PROX1, MTUS1, HEG1, RASGRF2, TCF4, RAPGEF4",
    g = "MMRN1, TFF3, CCL21, DOCK9, F8, PLAT, TSPAN7",
    h = "PECAM1, MMRN1, ERG, CCL21, KDR, LIFR, MTUS1, HEG1, SPRY1, EPB41L4A, ZNF521, ID1, TNFRSF10D, CCL14, TCF4",
    i = "PECAM1, PLVAP, TIE1, NOS3, CCL21, LDB2, LIFR, PODXL, SPRY1, ZNF521, ITGA6, DIPK2B, TCF4, PLAT, RAPGEF4",
    j = "CDH5, FLT1, NOS3, TFF3, ADGRL4, PALMD, ITGB4, EPB41L4A, RASGRF2, EPAS1",
    k = "SOX17, HEY1",
    l = "VWF, EMCN, ACKR1, CLEC14A, PROX1, ADGRL4, LIFR, SPRY1, PTPRM, PIK3R3, NOTCH4, PLAT, RAPGEF3, CFI, EPAS1, OLFM1",
    m = "FLT1, TEK, PROX1, HEY1, LIFR, PALMD, CALCRL, HEG1, ID1, RAPGEF3",
    n = "MMRN1, ACKR1, PLVAP, NOS3, ERG, RAMP3, MTUS1, PTPRM, NOTCH4, ID1, CFI, OLFM1"),
  Fibroblast = list(
    a = "FBN1, TWIST2, FBLN1, MMP2, CFD, FGF7, C1S, GAS1, LOX, MFAP2, MXRA8, LRP1, NNMT, MEIS1",
    b = "DCLK1, PTPN13",
    c = "TWIST2, SCARA5, MMP2, CFD, CYGB, FOXP2",
    d = "APOD, GAS1, PCOLCE2, PCOLCE, SPOCK1, PMP22, CYGB, OSMR, PRICKLE2",
    e = "DCN, SCARA5, MFAP5, SFRP2, NEGR1, PCOLCE2, F3, GATA6, SNAI2",
    f = "CXCL14, LUM, SFRP2, COL6A3, MFAP2, NNMT",
    g = "CXCL14, FBLN1, SFRP2, BOC, SPON1, PLA2G2A, GAS1, IGF1, MXRA8, LAMB1, GATA6, PLPP3, CTSF, SERPINE2",
    h = "BOC, COL6A3, SPON1, LRP1, GATA6, PMP22, PLPP3, CTSF, OSMR",
    i = "DCN, LUM, MMP2, BOC, LOX, IGF1, MFAP2, SPOCK1, F3, SNAI2, PMP22, CTSF, OSMR",
    j = "MFAP5, FBLN1, IGF1, PTPN13",
    k = "SCARA5, FGF7, LOX, MEIS1, FOXP2",
    l = "NEGR1, COL6A3, SPON1, PLA2G2A, LOX, MFAP2, CTSK, NNMT, MEIS1, SERPINE2, CYGB, PTPN13",
    m = "MFAP5, FBLN1, CFD, COL6A3, PLA2G2A, PCOLCE2, DCLK1, PCOLCE, CTSK, F3, HSD11B1, SERPINE2, FOXP2, PRICKLE2",
    n = "APOD, CFD, NEGR1, FGF7, PLA2G2A, SLIT2, MXRA8, LRP1, LAMB1, SNAI2"))
## spelling of a gene as written in the list -> name in the marker list and on the panel: none here (every gene is written
## as in the marker lists). Genes are separated by commas or spaces.
ct_hand_spelling <- character(0)
ct_hand <- rbindlist(lapply(names(ct_hand_text), function(ct) rbindlist(lapply(names(ct_hand_text[[ct]]), function(k) {
  g <- strsplit(ct_hand_text[[ct]][[k]], "[,[:space:]]+")[[1]]; g <- g[nzchar(g)]
  if (!length(g)) return(NULL)                                         # no marker of this list selected in this cluster
  data.table(cell_type = ct, cluster = k, gene_as_written = g, gene = ifelse(g %in% names(ct_hand_spelling), ct_hand_spelling[g], g))
}))))
ct_hand <- unique(ct_hand, by = c("cell_type", "cluster", "gene"))

## ---- ct-spec
## The name of each cluster (Step 3), written from the evidence of Steps 1-2 (tables 'naming evidence' and 'check').
## The clusters are shared by the three slides (one combined clustering), so each name holds for the cells of Control,
## TAA and AAA in that cluster. n_cells: the number of cells of each cluster in this run (cells_cluster.csv); NA = not yet
## written. When given, it guards against applying these names to another clustering; when NA, the script fills it from
## the run and prints it, so that it can be copied here.
## In this run only cluster a carries a clear canonical set (smooth muscle). Clusters d-m show genes of several lists in
## small dots and have few or no significant FindAllMarkers genes: they are left unassigned (Unknown1-9), with the list
## they lean to as their naming list where one leads. list = NA: no list is red as a set; named from the unique genes.
## Unknown1-9 keep the numbering of the Dec 10 names of this run (spec_set3_..._Dec10).
ct_spec <- data.table(
  cluster  = c("a", "n", "i", "b", "k", "c", "d", "e", "f", "g", "h", "j", "l", "m"),
  n_cells  = NA_integer_,
  family   = c("SMC", "SMC", "EC", "Stromal", "Plasma", rep("Unknown", 9)),
  code     = c("SMC1", "SMC2", "EC", "Stromal", "Plasma", paste0("Unknown", 1:9)),
  full     = c(rep("Smooth muscle cells", 2), "Endothelial cells", "Stromal cells", "Plasma cells", rep("Unassigned cells", 9)),
  list     = c("Smooth muscle", "Smooth muscle", "Endothelial", NA, "Plasma cell", NA,
               "Macrophage", "Endothelial", "Macrophage", "Macrophage", "Endothelial", "Macrophage", "Endothelial", "Fibroblast"),
  state    = c("Contractile SMCs with ECM genes (MYH11+ CARMN+ MGP+ BGN+)",
               "DMD+ RYR2+ CACNA1C+ SMCs",
               "PLVAP+ LDB2+ PODXL+ microvascular ECs",
               "PDGFRA+ stromal-like cells (BCHE+ APOA1+)",
               "IgG+ IgK+ plasma-like cells (A1BG+ KRT18+)",
               "High-transcript cells, unassigned (RASA4+ MED15+ KRT18+)",
               "Unassigned, macrophage- and EC-leaning (cluster d)",
               "Unassigned, EC-leaning (GPM6A+ CCL14+ EMCN+)",
               "Unassigned, macrophage-leaning (SPI1+ CD86+ CYBB+)",
               "Unassigned, macrophage- and fibroblast-leaning (cluster g)",
               "Unassigned, T-cell, EC and macrophage genes (cluster h)",
               "Unassigned, macrophage-leaning (IL10+ MARCO+ C1QB+)",
               "Unassigned, EC-leaning (EPAS1+ NOTCH4+ VWF+)",
               "Unassigned, macrophage, fibroblast and T-cell genes (cluster m)"),
  rests_on = c(
    "ITGA8, TAGLN, ACTA2, PPP1R12B, C11orf96, CARMN, TPM2, ADIRF, FLNA, TPM1: 46 SMC markers selected, about 32 of them reddest in a, the only clear canonical set of the run; fibroblast genes (C1S, LRP1, NNMT, MMP2, MXRA8) and pericyte genes shared with mural cells also red; FindAllMarkers by fold change: MGP, FLNA, BGN, TPM2, COL6A2, VIM, CCN2, NEAT1, C11orf96, MYL6",
    "SLC25A4, RYR2, DMD, ID4, INHBA, TNFRSF11B, CACNA1C, TRAK2: 12 SMC markers selected, about 8 reddest in n, without the contractile core (TAGLN, ACTA2, MYH11 not raised); macrophage (LILRB1, S100A9, TREM2) and T-cell genes score higher in small dots; no FindAllMarkers gene (weak call, kept from the Dec 10 names of this run)",
    "PLVAP, LIFR, LDB2, ITGA6, PECAM1, NOS3, TCF4, PODXL, ZNF521: 15 endothelial markers selected, about 9 reddest in i; macrophage (LGALS9, HMOX1, OLR1) and fibroblast genes (LUM, MFAP2, LOX) also red; no FindAllMarkers gene (weak call)",
    "No marker of any list red as a set (2-3 per list, small dots); FindAllMarkers by fold change: BCHE, APOA1, MS4A2, PPP1R1B, SOX9, CAB39L, WASF1, SH3GL3, ADAM22, PDGFRA, all detected in about 10 % of its cells (weak call)",
    "IGHG1/2, IGKC, IGLC1/2, PSAT1, TP53INP1, PDK1: 9 plasma-cell markers selected, about 6 reddest in k, but JCHAIN, MZB1 and XBP1 not raised; FindAllMarkers by fold change: A1BG, IGHG1/2, COX2, COX1, IGKC, IGLL1, IGHV1-69, IGLL5, IGLC1/2, SNRPD1, with AC024901.1-1, KRT18, PTEN and MED15: the stressed high-transcript profile with immunoglobulins (weak call). Not an SMC that has lost its markers: on the dot plots k detects the genes of EVERY list in more cells than the other clusters (about 1.9x for smooth muscle, 1.9x fibroblast, 1.8x T cell, 1.7x macrophage, 2.1x plasma cell) without raising them (mean z about 0; ACTA2, TAGLN, MYH11 z <= 0, against 2.5 in a), and only 3 SMC markers pass the rule (46 in a); its leading FindAllMarkers genes are not the matrix genes of synthetic SMCs (MGP, BGN, COL6A2, FN1), which lead cluster a",
    "No list red as a set (at most 8 markers, 1 reddest; macrophage, plasma-cell and fibroblast genes in small dots); FindAllMarkers by fold change: RASA4, MED15, POM121, KRT18, TOMM40, ESRRA, PLA2G10, NDUFA3, HBA1/2, FAM30A, with AC024901.1-1 (pct.1 0.51): a high-transcript cluster (unassigned)",
    "Macrophage (TMEM37, GRK3, F13A1, CD68, FCER1G), endothelial (TNFRSF10D, IFI27, TSPAN7, TIE1) and T-cell genes red in small dots, none as a clear set; no FindAllMarkers gene (unassigned)",
    "Endothelial genes GPM6A, CCL14, EMCN, DIPK2B, ITGB4, HEY1 (13 selected, about 6 reddest in e) with macrophage genes (C1QA, MS4A4A, CSF1R, LYZ) about as strong; no FindAllMarkers gene (unassigned, EC-leaning)",
    "Macrophage genes SPI1, CD86, CPVL, CYBB, IRF5, LYVE1, IL10RA (22 selected, about 11 reddest in f) with T-cell genes (RASGRP1, ZAP70, TCF7, TRAC) close behind, small dots; no FindAllMarkers gene (unassigned, macrophage-leaning)",
    "Macrophage (TFRC, LY86, MAN1A1, LILRB4, MAFB) and fibroblast genes (SFRP2, IGF1, LAMB1, PLPP3) red in small dots; FindAllMarkers: POLK only (unassigned)",
    "T-cell (KLRB1, SLAMF6, CD3G, IL7R), endothelial (ERG, CCL21, MTUS1, KDR) and macrophage genes about equally strong, small dots; FindAllMarkers: UBR5, VIPR1 only (unassigned)",
    "Macrophage genes IL10, MARCO, C1QB, PSD3, SIGLEC1 (17 selected, about 5 reddest in j) with T-cell genes (SLAMF1, IL2RA, KLRD1, LEF1) close behind, small dots; no FindAllMarkers gene (unassigned, macrophage-leaning)",
    "Endothelial genes EPAS1, NOTCH4, PIK3R3, OLFM1, VWF, CLEC14A, PLAT (16 selected, about 7 reddest in l) with macrophage genes (MS4A7, C3AR1, CD163) about as strong; FindAllMarkers: CYTH1 only (unassigned, EC-leaning)",
    "Macrophage (RGL1, CD14, FCGR2B, FOLR2), fibroblast (DCLK1, FBLN1, COL6A3, F3) and T-cell genes about equally strong, small dots; FindAllMarkers: COLEC12 only (unassigned)"))
fam_cols <- c(SMC = "#0067A5", EC = "#BE0032", Stromal = "#F38400", Plasma = "#604E97", Unknown = "#848482")
sub_cols <- c(SMC1 = "#00416B", SMC2 = "#7FD1C8", EC = "#BE0032", Stromal = "#F38400", Plasma = "#604E97",
              Unknown1 = "#F3C300", Unknown2 = "#A1CAF1", Unknown3 = "#C2B280", Unknown4 = "#8DB600", Unknown5 = "#008856",
              Unknown6 = "#E68FAC", Unknown7 = "#F99379", Unknown8 = "#875692", Unknown9 = "#654522")
slide_cols <- c(Control = "#2A7F78", TAA = "#B5651D", AAA = "#A3283C")   # as in the combined-object plot of Step 1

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
ct_check[, status := fifelse(is.na(rank_of_naming_list), paste0("CHECK: no marker of the naming list selected; named from its unique genes; ", strongest_list, " ranks first"),
                      fifelse(rank_of_naming_list == 1, "OK: the naming list is the strongest",
                             paste0("CHECK: the naming list ranks ", rank_of_naming_list, "; ", strongest_list, " ranks first")))]
setcolorder(ct_check, c("cluster", "code", "state", "list", "rank_of_naming_list", "status"))
ct_check <- ct_check[match(ct_spec$cluster, cluster)]

## ---- ct-step4
## Step 4. Unique genes (FindAllMarkers): significant genes of each cluster ranked by pct.1 (ties by avg_log2FC); a
## gene is unique to a cluster when it is in that cluster's top N and in no other cluster's top N. The top N is the
## value of the sweep at which every lncRNA probe significant in the run is a unique gene of one cluster (all its
## counts in one group): the largest N of the first run of such values, so that the probes stay in one cluster with as
## many unique genes as possible.
setorderv(fam, c("cluster", "pct.1", "avg_log2FC"), c(1, -1, -1))
fam[, rank_pct1 := seq_len(.N), by = cluster]
unique_at <- function(N) { t <- fam[rank_pct1 <= N]; t[, k := uniqueN(cluster), by = gene]; t[k == 1][, k := NULL][] }
sweep <- rbindlist(lapply(topn_sweep, function(N) { u <- unique_at(N)
  merge(data.table(cluster = lv_abc), u[, .(unique_genes = .N, lnc_captured = paste(intersect(lnc_genes, gene), collapse = ", "),
                                            genes = paste(gene, collapse = ", ")), by = cluster], all.x = TRUE)[, top_N := N] }))
sweep[is.na(unique_genes), `:=`(unique_genes = 0L, lnc_captured = "", genes = "")]
setcolorder(sweep, c("top_N", "cluster"))
lnc_sig <- fam[gene %in% lnc_genes]
## for each N of the sweep: how many of the significant lncRNA probes are a unique gene of one cluster (all its signal
## in one group). The N used makes the most probes unique (all of them if possible): the largest N of the first run of
## such values. In this run only AC024901.1-1 is significant, in two clusters (c and k), so it cannot be unique to one
## cluster; LINC02398, AC024901.1-2, -3 and AC005332.9 are significant in no cluster.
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

## ---- ct-per-slide
## Step 6. The cells of Control, of TAA and of AAA in each cell type and cell subtype (the clusters are shared by the three slides)
slide_col <- intersect(c("condition", "study"), names(cc_all))[1]
per_slide <- cc_all[, .(cells = .N), by = .(cluster, slide = get(slide_col))]
per_slide <- merge(per_slide, ct_spec[, .(cluster, cell_type = family, cell_subtype = code, cell_state = state)], by = "cluster")
per_slide[, pct_of_slide := round(100 * cells / sum(cells), 2), by = slide]
per_slide[, pct_of_cluster := round(100 * cells / sum(cells), 1), by = cluster]
per_slide_sub <- dcast(per_slide, cluster + cell_subtype + cell_state ~ slide, value.var = c("cells", "pct_of_slide", "pct_of_cluster"), fill = 0)
per_slide_sub <- per_slide_sub[match(ct_spec$cluster, cluster)]
per_slide_type <- dcast(per_slide[, .(cells = sum(cells)), by = .(cell_type, slide)][, pct_of_slide := round(100 * cells / sum(cells), 2), by = slide],
                        cell_type ~ slide, value.var = c("cells", "pct_of_slide"), fill = 0)
per_slide_type <- per_slide_type[order(match(cell_type, names(fam_cols)))]
fwrite(per_slide_sub, file.path(ct_dir, "Cells_per_slide_per_cell_subtype.csv"))
fwrite(per_slide_type, file.path(ct_dir, "Cells_per_slide_per_cell_type.csv"))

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

## ---- ct-plots-per-slide
## 5. the share of each cell type and cell subtype in Control, TAA and AAA (stacked bars), and the slide of the cells of each cluster
dps <- file.path(ct_dir, "per_slide"); dir.create(dps, showWarnings = FALSE)
slides <- names(slide_cols)[names(slide_cols) %in% per_slide$slide]
for (lv_set in c("cell_type", "cell_subtype")) {
  d <- per_slide[, .(cells = sum(cells)), by = c("slide", lv_set)]; setnames(d, lv_set, "lab")
  d[, pct := 100 * cells / sum(cells), by = slide]
  cl <- if (lv_set == "cell_type") fam_cols else sub_cols
  d[, lab := factor(lab, levels = rev(names(cl)[names(cl) %in% lab]))][, slide := factor(slide, levels = slides)]
  p <- ggplot(d, aes(slide, pct, fill = lab)) + geom_col(width = 0.7, colour = "white", linewidth = 0.2) +
    scale_fill_manual(values = cl, name = NULL, breaks = names(cl)) + labs(x = NULL, y = "% of the cells of the slide",
    title = paste0("Composition of each slide by ", gsub("_", " ", lv_set)), subtitle = study) + theme_minimal(base_size = 13) +
    theme(plot.title = element_text(face = "bold"), axis.text.x = element_text(face = "bold"), legend.text = element_text(face = "bold"))
  ggsave(file.path(dps, paste0("Composition_by_", lv_set, ".tiff")), p, width = 8, height = 7, dpi = dpi, device = "tiff",
         compression = "lzw", bg = "white")
}
d <- copy(per_slide)[, row := factor(paste0(cell_subtype, " (", cluster, ")"), levels = rev(paste0(ct_spec$code, " (", ct_spec$cluster, ")")))]
p <- ggplot(d, aes(pct_of_cluster, row, fill = factor(slide, levels = slides))) + geom_col(width = 0.75) +
  scale_fill_manual(values = slide_cols, name = "Slide") + labs(x = "% of the cells of the cluster", y = NULL,
  title = "Slide of the cells of each cluster", subtitle = study) + theme_minimal(base_size = 13) +
  theme(plot.title = element_text(face = "bold"), axis.text.y = element_text(face = "bold"))
ggsave(file.path(dps, "Slide_of_the_cells_of_each_cluster.tiff"), p, width = 9, height = 7, dpi = dpi, device = "tiff",
       compression = "lzw", bg = "white")

## ---- ct-workbook
wb <- createWorkbook(); hs <- createStyle(textDecoration = "bold", fgFill = "#DCE6F1", wrapText = TRUE)
sheets <- list(`1_Table1_genes` = table1, `2_Table2_cell_types` = table2, `3_StepA_reading` = step_reading,
               `4_Arranged_per_list` = arranged, `5_Naming_evidence` = ev_list, `6_Check_names` = ct_check,
               `7_TopN_sweep` = sweep, `8_Unique_genes` = uniq, `9_lncRNAs` = lnc_table, `10_Genes_to_plot` = genes_plot,
               `11_Selected_by_eye` = ct_hand, `12_Rule` = rule_tab, `13_Rule_check` = rule_check,
               `15_Per_slide_subtype` = per_slide_sub, `16_Per_slide_type` = per_slide_type,
               `14_Settings` = data.table(setting = c("dot-plot values read", "dot-size classes (%)", "top-N sweep", "top N used",
                                                      "unique genes plotted", "lncRNA probes", "caps of the dot plots"),
                                          value = c(paste0("dotplot_", ct_cap_read, "%"), paste(size_breaks, collapse = ", "),
                                                    paste(topn_sweep, collapse = ", "), top_n_unique, n_unique_plot,
                                                    paste(lnc_genes, collapse = ", "), paste(caps_ct, collapse = ", "))))
for (s in names(sheets)) { addWorksheet(wb, s); writeData(wb, s, sheets[[s]], headerStyle = hs); freezePane(wb, s, firstRow = TRUE)
  setColWidths(wb, s, cols = seq_len(ncol(sheets[[s]])), widths = if (s %in% c("1_Table1_genes", "2_Table2_cell_types")) 45 else 16) }
for (i in seq_len(nrow(table2))) addStyle(wb, "2_Table2_cell_types", createStyle(fgFill = sub_cols[table2$`Cell type`[i]],
  fontColour = "white", textDecoration = "bold"), rows = i + 1, cols = 2)
saveWorkbook(wb, file.path(ct_dir, paste0("Final_celltyping_", study, ".xlsx")), overwrite = TRUE)
message("Cell typing done: ", nrow(ct_spec), " clusters named; results in ", ct_dir)
print(table2[, 1:4])

## =============================================================================
## END: the combined clustering, its results and the cell typing of its shared clusters are finished.
## =============================================================================
message("\nRESULTS FOLDER:  ", res_dir, "\nCHOSEN RUN:      ", n_dir, "  (", n_used, " clusters, shared by Control, TAA and AAA)",
        "\nR TABLES/PLOTS:  ", r_out, "\nCELL TYPING:     ", ct_dir)
