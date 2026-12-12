## =============================================================================
## TAA_Script2_Quality_Control.R - quality control: QC 03 to QC 09, per tissue section, and filtering
## Lives in: Cosmx_analysis/Scripts_TAA_Final_Dec_2026/TAA_Script2_Quality_Control.R
## =============================================================================
## Same code as the workbook page "Quality control" (03_quality_control.qmd).
## Methods: E. Metzger, A Guide to Whole Transcriptome CosMx SMI Analysis, Ch. 3 Quality Processing
##   https://nanostring-biostats.github.io/CosMx-Analysis-Scratch-Space/guides/the-wtx-guide/quality-processing.html
## and P. Danaher, Basic analysis vignette, section 4 QC
##   https://nanostring-biostats.github.io/CosMx-Analysis-Scratch-Space/posts/vignette-basic-analysis-updated/01_preprocessing.html#qc
##
## QC combination for TAA: QC03_04_05_06_07_08_09_200counts
##   03 nCount_RNA < 200 | 04 Area > 30,000 px | 05 FOV QC per section | 06 mean +/- 2.5 SD (log10) per section
##   07 0 < SplitRatioToLocal < 0.5 | 08 smoothed log2(SBR) < 0 | 09 ProSeg purity < 0.5 per section
##   A cell is removed if ANY QC flags it; its transcripts are removed with it.
## OTHER QCs EXPLORED (end of script): QC03_04_05_06_07_08_09_100counts and QC03_04_05_06_07_08_09_50counts: QC 03 at 100 and 50
##   transcripts, every other setting the same; each saved in its own folder next to the 200-transcript one.
##   QC 08 uses log2(SBR) < 0 (the WTX guide threshold) for TAA; only Control uses < -1.
##
## RE-USES WHAT IS ALREADY DONE: a QC whose flag file exists is read, not recomputed (delete the flag file
##   to recompute it); FOV QC and ProSeg skip finished sections; transcript maps are redrawn only if a flag
##   file is newer; the filtered object is remade only if its cells change (an old one is archived, not deleted).
##   Folders and flag names are those of TAA_Script2_QC_03_to_09.R, so its results are re-used. ProSeg output of the
##   archived 5-section run is copied for a section whose prepared transcripts are byte-identical (qc: proseg:
##   reuse_proseg_from_archive). If runFOVQC (QC 05) or ProSeg (QC 09) fails for a section, the other sections go on;
##   the flag is saved as *_INCOMPLETE.RDS (cells of that section not flagged) and the section is retried next run.
##
## Needs: config_TAA.yaml and functions_TAA.R in script_dir; the outputs of TAA_Script1_Loading.R (6 sections)
## Sections: S1_sec01 ... S1_sec06
## Writes to: paths: qc_dir (QC_TAA/) and <paths: qc_counts_dir>/QC03_04_05_06_07_08_09_200counts/
## RUN: step by step (Cmd+Enter), or  source("TAA_Script2_Quality_Control.R", echo = TRUE)
## =============================================================================


## =============================================================================
## SET-UP: packages, configuration file, helper functions, the QC combination, folders
## =============================================================================
suppressPackageStartupMessages({
  library(yaml); library(data.table); library(Matrix); library(ggplot2); library(dbscan); library(scales)
})

## folder holding config_TAA.yaml and functions_TAA.R
script_dir <- "/Users/maryamuhabilausman/Desktop/Cosmx_analysis/Scripts_TAA_Final_Dec_2026"   # <- change here
cfg <- read_yaml(file.path(script_dir, "config_TAA.yaml"), fileEncoding = "UTF-8")
source(file.path(script_dir, "functions_TAA.R"))
if (!exists("%||%", mode = "function")) `%||%` <- function(a, b) if (is.null(a)) b else a

## stop at once if functions_TAA.R is an older version
need_fun <- c("fmt", "gsave", "save_png", "png_name", "slide_wh", "grid_dims", "get_counts", "export_files", "slide_of_cell", "slide_shifts",
              "nc_nf_flag", "smoothed_sbr", "sbr_cut", "prepare_transcripts", "proseg_binary", "proseg_args", "quote_for_shell",
              "score_proseg_section", "draw_flag_slide", "draw_flag_grid", "save_flag_per_section", "upset_cells", "upset_tx",
              "build_filtered_object", "sections_signature", "check_sections_signature", "latest_archive")
miss_fun <- need_fun[!vapply(need_fun, exists, logical(1), mode = "function")]
if (length(miss_fun)) stop("functions_TAA.R does not define: ", paste(miss_fun, collapse = ", "))

## the QC combination used for TAA: all seven QCs; QC 03 < 200 transcripts; QC 08 log2(SBR) < 0
qc_version <- list(tag = "QC03_04_05_06_07_08_09_200counts", qc03_count = 200, sbr_threshold = 0)

## folders
load_dir <- cfg$paths$load_dir                                   # input: the loading step
qc_root  <- cfg$paths$qc_dir                                     # one sub-folder per QC (flags, tables, plots)
out_dir  <- file.path(cfg$paths$qc_counts_dir, qc_version$tag)   # combined flags, transcript maps, filtered data
dpi      <- cfg$plot_dpi %||% 300
q        <- cfg$qc
for (d in c(qc_root, out_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

## median / quantile as numbers (median() of an integer column changes type with group size)
med  <- function(x) as.numeric(stats::median(x, na.rm = TRUE))
quan <- function(x, p) unname(as.numeric(stats::quantile(x, p, na.rm = TRUE)))
## section names in natural order: C2 before C10
section_order <- function(x) {
  u <- unique(as.character(x)); u <- u[!is.na(u)]
  num <- suppressWarnings(as.numeric(sub("^.*?([0-9]+)$", "\\1", u, perl = TRUE)))
  num[!grepl("[0-9]$", u)] <- NA_real_
  u[order(sub("[0-9]+$", "", u), num, u)]
}

## flag files: one TRUE/FALSE per cell, named by cell_id
save_flag <- function(flag, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  base::saveRDS(setNames(flag, metadata$cell_id), path)
  message("saved ", basename(path), ": ", fmt(sum(flag)), " of ", fmt(length(flag)), " cells flagged")
}
read_flag <- function(path) {
  x <- readRDS(path)
  stopifnot("the cells of this flag file differ from the loading step - delete it and run again" = identical(names(x), metadata$cell_id))
  message(basename(path), ": found - read, not recomputed")
  unname(x)
}
## simple QCs: read the saved flag if there is one (warn if the rule now gives another result), else save the new one
read_or_save <- function(path, new) {
  if (!file.exists(path)) { save_flag(new, path); return(new) }
  old <- read_flag(path)
  if (!identical(old, new)) warning(basename(path), " differs from the rule applied now - delete it to recompute")
  old
}

## cells and transcripts flagged, per tissue section (the transcripts of a cell = its nCount_RNA)
qc_table <- function(flag) {
  d <- data.table(section_id = c(sec, rep("All sections", n_cells)), f = c(flag, flag),
                  tx = c(metadata$nCount_RNA, metadata$nCount_RNA))
  t <- d[, .(cells = .N, cells_flagged = sum(f), transcripts = sum(tx), transcripts_flagged = sum(tx[f])), by = section_id]
  t <- t[match(c(section_names, "All sections"), section_id)]
  t[, `:=`(pct_cells_flagged = round(100 * cells_flagged / cells, 2),
           pct_transcripts_flagged = round(100 * transcripts_flagged / transcripts, 2))]
  setcolorder(t, c("section_id", "cells", "cells_flagged", "pct_cells_flagged", "transcripts", "transcripts_flagged", "pct_transcripts_flagged"))
  t[]
}
## flagged cells: whole slide, grid of the sections, and one map per section
flag_maps <- function(flag, out, tag, title) {
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  save_png(function() draw_flag_slide(flag, xy_plot, sec, sec_pos, title, "flagged"), file.path(out, paste0("map_", tag, "_on_slide.png")), wh[1], wh[2], dpi)
  save_png(function() draw_flag_grid(flag, xy_plot, sec, section_names, title, "flagged"), file.path(out, paste0("map_", tag, "_per_section_grid.png")), 5 * gd[2], 10, dpi)
  save_flag_per_section(flag, xy_plot, sec, section_names, file.path(out, "per_tissue_section"), tag, title, "flagged", dpi)
}


## =============================================================================
## DATA FROM THE LOADING STEP
## =============================================================================
metadata <- readRDS(file.path(load_dir, "metadata_unfiltered.RDS"))     # one row per cell, with slide and section_id
xy_plot  <- readRDS(file.path(load_dir, "xy_plot_unfiltered.RDS"))      # cell positions for maps (mm)
stopifnot(identical(rownames(metadata), metadata$cell_id), identical(rownames(xy_plot), metadata$cell_id))
section_names <- section_order(metadata$section_id)
sec     <- as.character(metadata$section_id)
n_cells <- nrow(metadata)
md      <- as.data.table(metadata)[, section_id := as.character(section_id)]
sec_pos <- md[, .(x = mean(range(x_plot_mm)), y = max(y_plot_mm)), by = section_id]   # where section labels go on maps
wh      <- slide_wh(xy_plot)                                                           # map size with the slide's shape
gd      <- grid_dims(length(section_names))                                            # 2 rows of sections

## QC results in qc_root must have been made with these tissue sections
sig      <- sections_signature(metadata$cell_id, metadata$section_id)
check_sections_signature(load_dir, sig, "TAA_Script1_Loading.R")        # the loading folder holds these sections
sig_file <- file.path(qc_root, "_sections_signature.txt")
if (file.exists(sig_file) && !identical(readLines(sig_file)[1], sig))
  stop(qc_root, " holds QC results made with other tissue sections - move that folder aside and run again")
writeLines(c(sig, paste(length(section_names), "sections:", paste(section_names, collapse = ", ")), format(Sys.time())), sig_file)

md[, .(cells = .N, transcripts = sum(nCount_RNA), median_transcripts_per_cell = med(nCount_RNA),
       median_genes_per_cell = med(nFeature_RNA)), by = section_id][match(section_names, section_id)]


## =============================================================================
## QC 03: cells with fewer than 200 transcripts
## =============================================================================
d03 <- file.path(qc_root, "QC03_low_counts_200")
f03_file <- file.path(d03, "flag_low_counts_200.RDS")
f03 <- read_or_save(f03_file, metadata$nCount_RNA < qc_version$qc03_count)
qc_table(f03)

## ---- plots
save_png(function() {
  par(mfrow = gd, mar = c(4.5, 4.5, 4, 1), oma = c(0, 0, 2.5, 0))
  for (s in section_names) {
    i <- sec == s
    hist(log2(pmax(metadata$nCount_RNA[i], 1)), breaks = 100, col = "grey75", border = NA,
         xlab = "log2(transcripts per cell)", ylab = "cells",
         main = paste0(s, ": ", fmt(sum(f03[i])), " of ", fmt(sum(i)), " flagged (", round(100 * mean(f03[i]), 1), "%)"), cex.main = 0.95)
    abline(v = log2(qc_version$qc03_count), col = "red", lwd = 2)
  }
  mtext(paste0("QC 03: transcripts per cell; red line = ", qc_version$qc03_count, " transcripts"), outer = TRUE, font = 2)
}, file.path(d03, "01_hist_log2_transcripts_per_section.png"), 5 * gd[2], 9, dpi)
flag_maps(f03, d03, "QC03_low_counts_200", paste0("QC 03: cells with fewer than ", qc_version$qc03_count, " transcripts"))


## =============================================================================
## QC 04: cells with a very large area
## =============================================================================
d04 <- file.path(qc_root, "Area")
f04_file <- file.path(d04, "flag_large_area.RDS")
f04 <- read_or_save(f04_file, metadata$Area > q$area_threshold_px)
qc_table(f04)

## ---- plots
save_png(function() {
  par(mfrow = gd, mar = c(4.5, 4.5, 4, 1), oma = c(0, 0, 2.5, 0))
  for (s in section_names) {
    i <- sec == s
    hist(metadata$Area[i], breaks = 100, col = "grey75", border = NA, xlab = "Cell area (pixels)", ylab = "cells",
         main = paste0(s, ": ", fmt(sum(f04[i])), " of ", fmt(sum(i)), " flagged (", round(100 * mean(f04[i]), 2), "%)"), cex.main = 0.95)
    abline(v = q$area_threshold_px, col = "red", lwd = 2)
  }
  mtext(paste0("QC 04: cell area; red line = ", fmt(q$area_threshold_px), " pixels"), outer = TRUE, font = 2)
}, file.path(d04, "01_hist_cell_area_per_section.png"), 5 * gd[2], 9, dpi)
flag_maps(f04, d04, "QC04_large_area", paste0("QC 04: cells larger than ", fmt(q$area_threshold_px), " pixels"))


## =============================================================================
## QC 05: cells in FOVs with lost signal or biased expression (FOV QC, per section)
## =============================================================================
d05 <- file.path(qc_root, "05_1_QC_FOV")
f05_file <- file.path(d05, "flag_FOV_QC.RDS")
f05_incomplete <- file.path(d05, "flag_FOV_QC_INCOMPLETE.RDS")                        # written when runFOVQC failed for a section
sec_cache05 <- function(s) file.path(d05, "per_tissue_section", s, "fovqc_result.RDS")   # runFOVQC result of one section
if (file.exists(f05_file)) {
  f05 <- read_flag(f05_file); f05_used <- f05_file
} else {
  need05 <- section_names[!file.exists(sec_cache05(section_names))]                     # sections without a saved result
  if (length(need05)) {                                          # FOV QC code and count matrix only when a section must run
    suppressPackageStartupMessages({ library(ComplexHeatmap); library(circlize) })
    source(q$fov_qc$utils_url)                                   # runFOVQC(), mapFlaggedFOVs(), FOVSignalLossSpatialPlot()
    stopifnot(formals(runFOVQC)$max_totalcounts_loss == 0.6, formals(runFOVQC)$max_prop_loss == 0.6)
    barcodemap <- readRDS(url(q$fov_qc$barcodes_url))[[q$fov_qc$barcode_panel]]   # gene -> barcode map of the panel
    counts <- readRDS(file.path(load_dir, "counts_unfiltered.RDS"))               # cells x genes
    xy     <- readRDS(file.path(load_dir, "xy_unfiltered.RDS"))                   # positions on the slide (mm)
    stopifnot(identical(rownames(counts), metadata$cell_id))
  }
  f05 <- logical(n_cells); fov_rows <- list(); failed05 <- character(0)
  for (s in section_names) {
    i <- which(sec == s); sd5 <- dirname(sec_cache05(s)); dir.create(sd5, recursive = TRUE, showWarnings = FALSE)
    if (file.exists(sec_cache05(s))) {
      r <- readRDS(sec_cache05(s)); message("FOV QC ", s, ": result found - read")
    } else {
      message("FOV QC ", s, ": ", fmt(length(i)), " cells, ", uniqueN(metadata$fov[i]), " FOVs")
      r <- tryCatch(runFOVQC(counts = counts[i, , drop = FALSE], xy = xy[i, , drop = FALSE],
                             fov = as.character(metadata$fov[i]), barcodemap = barcodemap),
                    error = function(e) { warning(s, ": runFOVQC failed - ", conditionMessage(e)); NULL })
      if (is.null(r)) { failed05 <- c(failed05, s); next }
      base::saveRDS(r, sec_cache05(s))
      rx <- diff(range(xy[i, 1])); ry <- diff(range(xy[i, 2]))
      mw <- rx * 9 / max(rx, ry) + 1; mh <- ry * 9 / max(rx, ry) + 1.5
      try(save_png(function() { par(mar = c(4, 4, 4, 1)); mapFlaggedFOVs(r); title(paste0(s, ": flagged FOVs")) },
                   file.path(sd5, "01_flagged_FOVs_map.png"), mw, mh, dpi))
      try(save_png(function() { par(mar = c(4, 4, 4, 1)); FOVSignalLossSpatialPlot(r); title(paste0(s, ": signal loss")) },
                   file.path(sd5, "02_signal_loss_low_counts.png"), mw, mh, dpi))
    }
    f05[i] <- as.character(metadata$fov[i]) %in% as.character(r$flaggedfovs)
    if (length(r$flaggedfovs)) {
      fv <- as.character(r$flaggedfovs)
      lc <- fv %in% as.character(r$flaggedfovs_fortotalcounts); bi <- fv %in% as.character(r$flaggedfovs_forbias)
      fov_rows[[s]] <- data.table(section_id = s, fov = fv,
                                  reason = fifelse(lc & bi, "signal loss + bias", fifelse(lc, "signal loss", "bias")))
    }
  }
  fov05 <- if (length(fov_rows)) rbindlist(fov_rows) else data.table(section_id = character(), fov = character(), reason = character())
  fwrite(fov05, file.path(d05, "FOV_QC_flagged_FOVs.csv"))
  if (length(failed05)) {                                        # not final: these sections are tried again on the next run
    warning("QC 05: runFOVQC failed for ", paste(failed05, collapse = ", "), " - their cells are not flagged; flag saved as ",
            basename(f05_incomplete))
    save_flag(f05, f05_incomplete); f05_used <- f05_incomplete
  } else {
    save_flag(f05, f05_file); unlink(f05_incomplete); f05_used <- f05_file
  }
  if (length(need05)) { rm(counts, xy); invisible(gc()) }
}
## flagged FOVs of each section
md[, .(n_fov = uniqueN(fov), n_fov_flagged = uniqueN(fov[f05[.I]]),
       flagged_fovs = paste(sort(unique(fov[f05[.I]])), collapse = ", ")), by = section_id][match(section_names, section_id)]
qc_table(f05)

## ---- maps
flag_maps(f05, d05, "QC05_FOV_QC", "QC 05: cells in FOVs flagged by FOV QC")

## ---- why each FOV was flagged
f <- file.path(d05, "FOV_QC_flagged_FOVs.csv")
if (file.exists(f)) { r05 <- fread(f); if (nrow(r05)) r05[, intersect(c("section_id", "fov", "reason"), names(r05)), with = FALSE] }


## =============================================================================
## QC 06: cells with outlying transcript or gene counts (mean +/- 2.5 SD, per section)
## =============================================================================
d06 <- file.path(qc_root, "ncount_and_nfeature", "per_tissue_section")
f06_file <- file.path(d06, "flag_ncount_nfeature_per_section.RDS")
f06_new <- logical(n_cells); thr06 <- list()
for (s in section_names) {
  i <- sec == s
  r <- nc_nf_flag(metadata$nCount_RNA[i], metadata$nFeature_RNA[i], q$ncount_nfeature$n_sd)
  f06_new[i] <- r$flag
  thr06[[s]] <- data.table(section_id = s, counts_min = r$thr[["counts_min"]], counts_max = r$thr[["counts_max"]],
                           genes_min = r$thr[["features_min"]], genes_max = r$thr[["features_max"]])
}
thr06 <- rbindlist(thr06)
f06 <- read_or_save(f06_file, f06_new)
thr06                                                         # thresholds of each section
qc_table(f06)

## ---- plots
pd06 <- data.table(section_id = factor(sec, levels = section_names), nCount_RNA = metadata$nCount_RNA,
                   nFeature_RNA = metadata$nFeature_RNA, status = fifelse(f06, "flagged", "kept"))[order(status == "flagged")]
tl06 <- copy(thr06)[, section_id := factor(section_id, levels = section_names)]
p06 <- ggplot(pd06[nCount_RNA > 0 & nFeature_RNA > 0], aes(nFeature_RNA, nCount_RNA, colour = status)) +
  geom_point(alpha = 0.3, size = 0.3, shape = 16) + scale_colour_manual(values = c(kept = "grey40", flagged = "red")) +
  geom_vline(data = tl06, aes(xintercept = genes_min), lty = "dotted") + geom_vline(data = tl06, aes(xintercept = genes_max), lty = "dotted") +
  geom_hline(data = tl06, aes(yintercept = counts_min), lty = "dotted") + geom_hline(data = tl06, aes(yintercept = counts_max), lty = "dotted") +
  scale_x_log10() + scale_y_log10() + facet_wrap(~section_id, nrow = gd[1]) + theme_minimal() +
  guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))) +
  labs(title = "QC 06: transcripts and genes per cell; dotted lines = mean +/- 2.5 SD (log10) of each section",
       x = "genes per cell (nFeature_RNA)", y = "transcripts per cell (nCount_RNA)", colour = NULL)
gsave(p06, file.path(d06, "01_joint_distribution_per_section.png"), 4 * gd[2], 8, dpi)
flag_maps(f06, d06, "QC06_counts_features", "QC 06: cells with outlying transcript or gene counts")


## =============================================================================
## QC 07: cell fragments at FOV borders
## =============================================================================
d07 <- file.path(qc_root, "FOV_Borders", "all_cells")
f07_file <- file.path(d07, "flag_FOV_border_cells.RDS")
sr <- if ("SplitRatioToLocal" %in% names(metadata)) metadata$SplitRatioToLocal else rep(0, n_cells)
sr[is.na(sr)] <- 0
f07 <- read_or_save(f07_file, sr > 0 & sr < q$fov_border$split_ratio_threshold)
data.table(section_id = sec, border = sr > 0)[, .(cells = .N, border_cells = sum(border),
                                                  pct_border_cells = round(100 * mean(border), 2)), by = section_id][match(section_names, section_id)]
qc_table(f07)

## ---- plots
p07 <- ggplot(data.table(lr = log2(sr[sr > 0]), section_id = factor(sec[sr > 0], levels = section_names)),
              aes(lr, fill = lr < log2(q$fov_border$split_ratio_threshold))) +
  geom_histogram(bins = 60) + geom_vline(xintercept = log2(q$fov_border$split_ratio_threshold), colour = "red", lty = "dashed") +
  facet_wrap(~section_id, nrow = gd[1], scales = "free_y") +
  scale_fill_manual(values = c(`TRUE` = "red", `FALSE` = "grey50"), labels = c(`TRUE` = "flagged", `FALSE` = "kept"), name = NULL) +
  theme_minimal() + labs(x = "log2(SplitRatioToLocal), cells at an FOV border only", y = "cells",
                         title = "QC 07: size of FOV-border cells relative to their FOV; dashed line = 0.5 (log2 = -1)")
gsave(p07, file.path(d07, "01_split_ratio_per_section.png"), 4 * gd[2], 7, dpi)
flag_maps(f07, d07, "QC07_FOV_border", "QC 07: cell fragments at FOV borders")


## =============================================================================
## QC 08: cells in regions of low signal relative to background (log2(SBR) < 0)
## =============================================================================
d08 <- file.path(qc_root, "SBR", "all_cells")
sbr_file <- file.path(d08, "SBR_per_cell.csv")
thr08 <- qc_version$sbr_threshold
f08_file <- file.path(d08, if (thr08 == 0) "flag_low_SBR.RDS" else paste0("flag_low_SBR_log2_below_", gsub("-", "minus_", thr08), ".RDS"))
if (file.exists(sbr_file)) {
  s08 <- fread(sbr_file); message(basename(sbr_file), ": found - smoothing not repeated")
  stopifnot("SBR_per_cell.csv does not match the cells - delete it to recompute" = identical(s08$cell_id, metadata$cell_id))
} else {
  panel_file <- file.path(load_dir, "panel_sizes.csv")              # numbers of target genes and negative probes
  if (!file.exists(panel_file))                                     # written by the loading step; counted again if it is missing
    fwrite(data.table(n_rna_targets = ncol(readRDS(file.path(load_dir, "counts_unfiltered.RDS"))),
                      n_negprobes = ncol(readRDS(file.path(load_dir, "negprobes_unfiltered.RDS")))), panel_file)
  panel <- fread(panel_file)
  s08 <- data.table(cell_id = metadata$cell_id, slide = md$slide, section_id = sec)
  for (sl in unique(md$slide)) {                                    # neighbours never cross slides
    i <- which(md$slide == sl)
    r <- smoothed_sbr(metadata$x_slide_mm[i], metadata$y_slide_mm[i],
                      metadata$nCount_RNA[i] / panel$n_rna_targets, metadata$nCount_negprobes[i] / panel$n_negprobes,
                      q$sbr$bandwidth, q$sbr$weight_cutoff, q$sbr$max_neighbours, q$sbr$epsilon)
    s08[i, (names(r)) := r]
  }
  dir.create(d08, recursive = TRUE, showWarnings = FALSE); fwrite(s08, sbr_file)
}
f08 <- read_or_save(f08_file, s08$log2_SBR < thr08)
data.table(section_id = sec, l = s08$log2_SBR)[, .(median_log2_SBR = round(med(l), 2),
  cells_log2_SBR_below_0 = sum(l < 0), cells_log2_SBR_below_minus_1 = sum(l < -1)), by = section_id][match(section_names, section_id)]
qc_table(f08)

## ---- plots
d08m <- file.path(d08, paste0("log2_SBR_below_", thr08))
pd08 <- data.table(x = xy_plot[, 1], y = xy_plot[, 2], bin = sbr_cut(s08$log2_SBR))
p08 <- ggplot(pd08, aes(x, y, colour = bin)) + geom_point(size = 0.05) + scale_colour_manual(values = sbr_colors, drop = FALSE) +
  geom_text(data = sec_pos, aes(x, y, label = section_id), inherit.aes = FALSE, vjust = -0.5, fontface = "bold") +
  coord_fixed() + theme_bw() + guides(colour = guide_legend(override.aes = list(size = 5))) +
  labs(colour = "log2(SBR)", title = "QC 08: spatially smoothed signal-to-background ratio", x = "x (mm)", y = "y (mm)")
gsave(p08, file.path(d08, "01_smoothed_SBR_on_slide.png"), 12, 9, dpi)
p08h <- ggplot(data.table(l = s08$log2_SBR, section_id = factor(sec, levels = section_names))[is.finite(l)], aes(l)) +
  geom_histogram(bins = 100, fill = "steelblue") + geom_vline(xintercept = thr08, colour = "red", lty = "dashed") +
  facet_wrap(~section_id, nrow = gd[1], scales = "free_y") + theme_minimal() +
  labs(x = "smoothed log2(SBR)", y = "cells", title = paste0("QC 08: smoothed log2(SBR) of each section; dashed line = ", thr08))
gsave(p08h, file.path(d08, "02_log2_SBR_histogram_per_section.png"), 4 * gd[2], 7, dpi)
flag_maps(f08, d08m, "QC08_low_SBR", paste0("QC 08: cells with smoothed log2(SBR) below ", thr08))


## =============================================================================
## QC 09: cells whose transcripts ProSeg splits between several cells (purity < 0.5, per section)
## =============================================================================
p09 <- q$proseg
dir_ps  <- file.path(qc_root, "QC_Proseg", "per_tissue_section")
dir_in  <- file.path(dir_ps, "01_prepared_transcripts")          # transcripts of each section, linked to their AtoMx cell
dir_raw <- file.path(dir_ps, "02_proseg_raw_output")             # ProSeg output of each section
dir_res <- file.path(dir_ps, "03_results")
f09_file   <- file.path(dir_res, "flag_ProSeg_low_purity.RDS")
f09_incomplete <- file.path(dir_res, "flag_ProSeg_low_purity_INCOMPLETE.RDS")      # written when a section could not be scored
res09_file <- file.path(dir_res, "02_ProSeg_purity_all_cells.csv")
tx_prep_file <- function(s) file.path(dir_in, paste0(s, "_tx_prepared.csv.gz"))
if (file.exists(f09_file) && file.exists(res09_file)) {
  f09 <- read_flag(f09_file); f09_used <- f09_file
  res09 <- fread(res09_file)
  stopifnot(identical(res09$cell_id, metadata$cell_id))
} else {
  ## 1. transcripts of each section from the export's transcript file (only for slides with a section not yet prepared;
  ##    _tx_prepared_all_slides_OK.txt, also written by TAA_Script2_QC_03_to_09.R, marks this step as finished)
  ok_file     <- file.path(dir_in, "_tx_prepared_all_slides_OK.txt")
  sec_slide   <- unique(md[, .(slide, section_id = as.character(section_id))])
  need_slides <- sec_slide[, .(done = all(file.exists(tx_prep_file(section_id)))), by = slide][done == FALSE, slide]
  if (file.exists(ok_file)) message(basename(ok_file), ": transcripts already prepared - not prepared again")
  if (length(need_slides) && !file.exists(ok_file)) {
    exp_dir <- cfg$paths$export_dir                                # the export; if moved, the single folder in 00_AtoMx_export
    if (is.null(exp_dir) || !dir.exists(exp_dir)) {
      cand <- list.dirs(file.path(cfg$paths$results_root, "00_AtoMx_export"), recursive = FALSE)
      stopifnot("AtoMx export not found - set paths: export_dir in config_TAA.yaml" = length(cand) == 1)
      exp_dir <- cand
    }
    tx_files <- export_files(exp_dir)$tx
    stopifnot("no *_tx_file.csv.gz in the export" = length(tx_files) > 0)
    file_is_slide <- function(f, sl) {                            # the "cell" column (c_<slide>_...), else the file name
      h <- names(fread(f, nrows = 0))
      if ("cell" %in% h) { cc <- fread(f, select = "cell", nrows = 20000)$cell; cc <- cc[grepl("^c_", cc)]
        if (length(cc)) return(names(sort(table(slide_of_cell(cc)), decreasing = TRUE))[1] == sl) }
      "slide_name" %in% names(md) && grepl(md[slide == sl, slide_name][1], basename(f), fixed = TRUE)
    }
    for (sl in need_slides) {
      f <- if (length(tx_files) == 1) tx_files else tx_files[vapply(tx_files, file_is_slide, TRUE, sl = sl)]
      stopifnot("no single transcript file for this slide" = length(f) == 1)
      prepare_transcripts(f, metadata[md$slide == sl, ], dir_in, p09$min_pct_tx_matched, cfg$control_probe_regex)
    }
    writeLines(paste("written:", Sys.time()), ok_file)
  }
  ## 2. ProSeg on each section that has prepared transcripts (a section whose output exists is not run again)
  has_tx <- file.exists(tx_prep_file(section_names))
  if (!any(has_tx)) stop("no prepared transcripts in ", dir_in)
  if (!all(has_tx)) warning("QC 09: no prepared transcripts for ", paste(section_names[!has_tx], collapse = ", "),
                            " - their cells are not evaluated")
  done09 <- file.exists(file.path(dir_raw, section_names, "transcript-metadata.csv")) & !isTRUE(p09$rerun_proseg)
  if (any(has_tx & done09)) message("ProSeg: output found for ", paste(section_names[has_tx & done09], collapse = ", "), " - not run again")
  todo09 <- section_names[has_tx & !done09]
  ## ProSeg output of the archived run (QC_TAA_archive_..., the 5-section run) whose input file is byte-identical to this section's
  old_qc_root <- latest_archive(qc_root)
  reusable_proseg <- function(s) {
    if (!isTRUE(p09$reuse_proseg_from_archive %||% TRUE) || isTRUE(p09$rerun_proseg) || is.null(old_qc_root)) return(NULL)
    old_ps <- file.path(old_qc_root, "QC_Proseg", "per_tissue_section")
    cand   <- list.files(file.path(old_ps, "01_prepared_transcripts"), pattern = "_tx_prepared\\.csv\\.gz$", full.names = TRUE)
    cand   <- cand[file.size(cand) == file.size(tx_prep_file(s))]
    for (f in cand) if (identical(unname(tools::md5sum(f)), unname(tools::md5sum(tx_prep_file(s))))) {
      od_old <- file.path(old_ps, "02_proseg_raw_output", sub("_tx_prepared\\.csv\\.gz$", "", basename(f)))
      if (file.exists(file.path(od_old, "transcript-metadata.csv"))) return(od_old)
    }
    NULL
  }
  bin <- NULL
  for (s in todo09) {
    od <- file.path(dir_raw, s); dir.create(od, recursive = TRUE, showWarnings = FALSE)
    od_old <- reusable_proseg(s)
    if (!is.null(od_old)) {
      file.copy(list.files(od_old, full.names = TRUE, all.files = TRUE, no.. = TRUE), od, recursive = TRUE, overwrite = TRUE)
      writeLines(c(paste("ProSeg output copied:", Sys.time()), paste("from:", od_old)), file.path(od, "proseg_reused_from_archive.txt"))
      message("ProSeg ", s, ": same transcripts as ", basename(od_old), " of the archived run - output copied, not run again"); next
    }
    if (is.null(bin)) { bin <- proseg_binary(p09$binary); hdr <- names(fread(tx_prep_file(s), nrows = 0)) }
    a <- proseg_args(tx_prep_file(s), od, p09, has_z = "z" %in% hdr, has_comp = "CellComp" %in% hdr,
                     excluded_regex = cfg$control_probe_regex)
    writeLines(paste(bin, paste(quote_for_shell(a), collapse = " ")), file.path(od, "proseg_command.txt"))
    message("ProSeg ", s, ": running ...")
    writeLines(tryCatch(suppressWarnings(system2(bin, quote_for_shell(a), stdout = TRUE, stderr = TRUE)),
                        error = function(e) paste("system2 error:", conditionMessage(e))), file.path(od, "proseg_run_log.txt"))
    if (!file.exists(file.path(od, "transcript-metadata.csv"))) warning("ProSeg wrote no output for ", s, " - see proseg_run_log.txt")
  }
  ## 3. purity of every AtoMx cell (a section that cannot be scored leaves its cells not evaluated)
  pur <- rbindlist(lapply(section_names, function(s) tryCatch(score_proseg_section(s, dir_in, dir_raw, p09),
                   error = function(e) { warning("purity scoring failed for ", s, ": ", conditionMessage(e)); NULL })), fill = TRUE)
  stopifnot("ProSeg purity could not be computed for any section - see the warnings" = nrow(pur) > 0)
  missing09 <- setdiff(section_names, pur$section_id)
  i <- match(metadata$cell_id, pur$seurat_cell)
  res09 <- data.table(cell_id = metadata$cell_id, section_id = sec, n_transcripts_evaluated = pur$n_transcripts_evaluated[i],
                      n_proseg_cells_spanned = pur$n_proseg_cells_spanned[i], purity = pur$purity[i])
  res09[, evaluated := !is.na(purity)][, flagged := evaluated & purity < p09$purity_threshold]
  dir.create(dir_res, recursive = TRUE, showWarnings = FALSE); fwrite(res09, res09_file)
  f09 <- res09$flagged
  if (length(missing09)) {                                       # not final: these sections are tried again on the next run
    warning("QC 09: no purity for ", paste(missing09, collapse = ", "), " - their cells are not flagged; flag saved as ",
            basename(f09_incomplete))
    save_flag(f09, f09_incomplete); f09_used <- f09_incomplete
  } else {
    save_flag(f09, f09_file); unlink(f09_incomplete); f09_used <- f09_file
  }
}
data.table(section_id = sec, purity = res09$purity)[, .(cells = .N, cells_evaluated = sum(!is.na(purity)),
  median_purity = round(med(purity), 3)), by = section_id][match(section_names, section_id)]
qc_table(f09)

## ---- plots
p09h <- ggplot(data.table(purity = res09$purity, section_id = factor(sec, levels = section_names))[!is.na(purity)], aes(purity)) +
  geom_histogram(bins = 50, fill = "steelblue") + geom_vline(xintercept = p09$purity_threshold, colour = "red", lty = "dashed") +
  facet_wrap(~section_id, nrow = gd[1], scales = "free_y") + theme_minimal() +
  labs(x = "ProSeg purity", y = "cells", title = "QC 09: ProSeg purity of evaluated cells; dashed line = 0.5")
gsave(p09h, file.path(dir_res, "01_purity_histogram_per_section.png"), 4 * gd[2], 7, dpi)
flag_maps(f09, dir_res, "QC09_ProSeg_purity", "QC 09: cells with ProSeg purity below 0.5")


## =============================================================================
## FLAGGED CELLS AND TRANSCRIPTS ON THE TISSUE, QC BY QC
## =============================================================================
qc_info <- data.table(
  label = c("QC03_low_counts_200", "QC04_large_area", "QC05_FOV_QC", "QC06_counts_features",
            "QC07_FOV_border", "QC08_low_SBR", "QC09_ProSeg_purity"),
  heading = c("QC 03: low transcript counts", "QC 04: very large cells", "QC 05: FOV QC", "QC 06: outlying transcript or gene counts",
              "QC 07: fragments at FOV borders", "QC 08: low signal relative to background", "QC 09: low ProSeg purity"),
  rule = c(paste0("Cells with fewer than ", qc_version$qc03_count, " transcripts"),
           paste0("Cells larger than ", fmt(q$area_threshold_px), " pixels (about ", round(q$area_threshold_px * cfg$px_um^2), " um2)"),
           "Cells in FOVs flagged for signal loss or biased expression",
           "Cells outside mean +/- 2.5 SD (log10) of transcripts or genes per cell of their section",
           "Cells at an FOV border smaller than half the average cell of the FOV",
           paste0("Cells with smoothed log2(SBR) below ", thr08),
           "Cells with ProSeg purity below 0.5"),
  dir = c(d03, d04, d05, d06, d07, d08m, dir_res),
  flag_file = c(f03_file, f04_file, f05_used, f06_file, f07_file, f08_file, f09_used))
flags   <- setNames(list(f03, f04, f05, f06, f07, f08, f09), qc_info$label)
removed <- Reduce(`|`, flags)                                    # flagged by ANY QC of the combination

## ---- transcript maps (redrawn only when a flag file is newer)
d_tx <- file.path(out_dir, "01_transcripts_in_flagged_cells"); dir.create(d_tx, recursive = TRUE, showWarnings = FALSE)
tx_sets  <- c(flags, list(all_QCs_combined = removed))
tx_title <- c(paste0(qc_info$heading, " - transcripts of flagged cells"),
              paste0("Transcripts removed with the cells of ", qc_version$tag))
tx_png   <- file.path(d_tx, paste0(sprintf("%02d", seq_along(tx_sets)), "_transcripts_", names(tx_sets), ".png"))
check_file <- file.path(d_tx, "check_transcripts_in_file_vs_nCount_RNA.csv")
need_tx <- !all(file.exists(c(tx_png, check_file))) || max(file.mtime(qc_info$flag_file)) > min(file.mtime(tx_png))
if (!need_tx) {
  message("transcript maps are newer than every flag file - not redrawn")
} else {
  shift_file <- file.path(load_dir, "slide_x_shift_for_plots.csv")     # x shift of each slide on whole-study maps
  shifts <- if (file.exists(shift_file)) fread(shift_file) else slide_shifts(md, cfg$slide_gap_mm %||% 2)
  dx_sec <- md[, .(slide = slide[1]), by = section_id][, dx := shifts$dx[match(slide, shifts$slide)]]
  while (dev.cur() > 1) dev.off()
  devs <- integer(length(tx_sets))
  for (k in seq_along(tx_sets)) {                                      # one open map per QC, filled section by section
    png(png_name(tx_png[k]), width = wh[1], height = wh[2], units = "in", res = dpi)
    par(mar = c(0, 0, 2.5, 0)); plot(NA, xlim = range(xy_plot[, 1]), ylim = range(xy_plot[, 2]), asp = 1, axes = FALSE, xlab = "", ylab = "")
    devs[k] <- dev.cur()
  }
  tx_n <- numeric(n_cells)                                             # transcripts of each cell in the transcript files
  for (s in section_names) {
    if (!file.exists(tx_prep_file(s))) { warning("no prepared transcripts for ", s); next }
    tx <- fread(tx_prep_file(s), select = c("seurat_cell", "x_global_px", "y_global_px", "target"))
    tx <- tx[!is.na(seurat_cell) & seurat_cell != "" & !grepl(cfg$control_probe_regex, target)]
    ci <- match(tx$seurat_cell, metadata$cell_id); stopifnot("transcripts of unknown cells" = !anyNA(ci))
    x <- tx$x_global_px * cfg$px_um / 1000 + dx_sec[section_id == s, dx]; y <- tx$y_global_px * cfg$px_um / 1000
    tx_n <- tx_n + tabulate(ci, nbins = n_cells)
    for (k in seq_along(tx_sets)) {
      fl <- tx_sets[[k]][ci]; dev.set(devs[k])
      points(x[!fl], y[!fl], pch = ".", col = "grey80"); points(x[fl], y[fl], pch = ".", col = "red")
    }
    message(s, ": ", fmt(nrow(tx)), " transcripts drawn"); rm(tx, ci, x, y); invisible(gc())
  }
  for (k in seq_along(tx_sets)) {
    dev.set(devs[k]); fl <- tx_sets[[k]]
    title(paste0(tx_title[k], ": ", fmt(sum(tx_n[fl])), " of ", fmt(sum(tx_n)), " transcripts (",
                 round(100 * sum(tx_n[fl]) / sum(tx_n), 2), "%)"), cex.main = 0.9)
    for (j in seq_len(nrow(sec_pos))) {
      i <- sec == sec_pos$section_id[j]
      text(sec_pos$x[j], sec_pos$y[j], pos = 3, xpd = NA, cex = 0.7, font = 2,
           labels = paste0(sec_pos$section_id[j], ": ", fmt(sum(tx_n[i & fl])), " of ", fmt(sum(tx_n[i])),
                           " (", round(100 * sum(tx_n[i & fl]) / sum(tx_n[i]), 1), "%)"))
    }
    dev.off()
  }
  fwrite(data.table(section_id = sec, in_file = tx_n, nCount_RNA = metadata$nCount_RNA)[
    , .(cells = .N, pct_cells_transcripts_in_file_equal_nCount_RNA = round(100 * mean(in_file == nCount_RNA), 2)), by = section_id],
    check_file)
}

## ---- check: transcripts in the files = nCount_RNA
fread(check_file)


## =============================================================================
## COMBINING FLAGS: QC03_04_05_06_07_08_09_200counts
## =============================================================================
d_comb <- file.path(out_dir, "02_combined_flags"); dir.create(d_comb, recursive = TRUE, showWarnings = FALSE)
## per cell: every flag, the QCs that flag it, removed or kept
fm    <- do.call(cbind, flags)                                   # cells x QCs, TRUE = flagged
combo <- apply(fm, 1, function(r) paste(colnames(fm)[r], collapse = "&"))
cells_qc <- data.table(cell_id = metadata$cell_id, section_id = sec, nCount_RNA = metadata$nCount_RNA, as.data.table(flags),
                       n_QCs = rowSums(fm), QCs_flagged = gsub("&", "; ", combo), removed = removed)
fwrite(cells_qc, file.path(d_comb, "all_cells_with_QC_flags.csv"))

## cells (w = 1) or transcripts (w = nCount_RNA) per section: flagged by each QC, removed by the combination, remaining
removed_table <- function(w) {
  rbindlist(lapply(c(section_names, "All sections"), function(s) {
    i <- if (s == "All sections") rep(TRUE, n_cells) else sec == s
    r <- data.table(section_id = s, before_QC = sum(w[i]))
    for (k in names(flags)) set(r, j = k, value = sum(w[i & flags[[k]]]))
    r[, `:=`(removed_any_QC = sum(w[i & removed]), pct_removed = round(100 * sum(w[i & removed]) / sum(w[i]), 2),
             remaining = sum(w[i & !removed]))]
  }))
}
cells_removed <- removed_table(rep(1, n_cells))
tx_removed    <- removed_table(metadata$nCount_RNA)
fwrite(cells_removed, file.path(d_comb, "cells_removed_per_QC_per_section.csv"))
fwrite(tx_removed,    file.path(d_comb, "transcripts_removed_per_QC_per_section.csv"))

## ---- cells removed, per QC and per section
cells_removed

## ---- transcripts removed, per QC and per section
tx_removed

## ---- UpSet plots and maps of removed cells
upset_cells(lapply(flags, function(f) metadata$cell_id[f]), file.path(d_comb, "01_upset_cells.png"))
key_counts <- data.table(combo = combo[removed], N = metadata$nCount_RNA[removed])[, .(N = sum(N)), by = combo]
upset_tx(key_counts, file.path(d_comb, "02_upset_transcripts.png"))
fwrite(cells_qc[removed == TRUE, .(n_cells = .N, n_transcripts = sum(nCount_RNA)), by = QCs_flagged][order(-n_cells)],
       file.path(d_comb, "cells_and_transcripts_per_QC_combination.csv"))
save_png(function() draw_flag_slide(removed, xy_plot, sec, sec_pos, paste0("Cells removed by ", qc_version$tag), "removed"),
         file.path(d_comb, "03_removed_cells_on_slide.png"), wh[1], wh[2], dpi)
save_png(function() draw_flag_grid(removed, xy_plot, sec, section_names, paste0("Cells removed by ", qc_version$tag), "removed"),
         file.path(d_comb, "04_removed_cells_per_section_grid.png"), 5 * gd[2], 10, dpi)
save_flag_per_section(removed, xy_plot, sec, section_names, file.path(d_comb, "per_tissue_section"), "removed_cells", qc_version$tag, "removed", dpi)


## =============================================================================
## REMOVING FLAGGED CELLS AND THEIR TRANSCRIPTS (filtered object and data)
## =============================================================================
keep_cells <- metadata$cell_id[!removed]
obj_file <- file.path(out_dir, paste0("seurat_QC_filtered_removed_", qc_version$tag, ".RDS"))
d_filt   <- file.path(out_dir, "03_filtered_data"); dir.create(d_filt, recursive = TRUE, showWarnings = FALSE)

## the filtered Seurat object: re-used if it already holds exactly these cells, otherwise (re)made;
## an object with other cells is moved to _archive_<date>, never deleted
make_obj <- TRUE
if (file.exists(obj_file)) {
  if (identical(colnames(readRDS(obj_file)), keep_cells)) {
    make_obj <- FALSE; message("filtered object found with exactly these cells - not remade")
  } else {
    arch <- file.path(out_dir, paste0("_archive_", format(Sys.time(), "%Y%m%d_%H%M%S"))); dir.create(arch)
    stopifnot(file.rename(obj_file, file.path(arch, basename(obj_file))))
    message("an earlier object with other cells was moved to ", arch)
  }
}
if (make_obj) {
  suppressPackageStartupMessages({ library(Seurat); library(SeuratObject) })
  stopifnot("seurat_with_sections.RDS not in the loading folder - run TAA_Script1_Loading.R" =
              file.exists(file.path(load_dir, "seurat_with_sections.RDS")))
  obj <- readRDS(file.path(load_dir, "seurat_with_sections.RDS"))
  stopifnot("cells of seurat_with_sections.RDS differ from the metadata" = identical(colnames(obj), metadata$cell_id))
  obj$condition <- cfg$condition                                   # "TAA"
  obj$sample_id <- unname(as.character(obj$section_id))
  md_all  <- obj[[]]
  rna_all <- get_counts(obj, "RNA")
  ctrl_counts <- lapply(setNames(nm = setdiff(SeuratObject::Assays(obj), "RNA")), function(a) get_counts(obj, a))
  centroids <- lapply(setNames(nm = SeuratObject::Images(obj)), function(im) SeuratObject::GetTissueCoordinates(obj[[im]], which = "centroids"))
  rm(obj); invisible(gc())
  obj_f <- build_filtered_object(NULL, keep_cells, md_all, ctrl_counts, rna_all, centroids)   # checks counts and metadata inside
  base::saveRDS(obj_f, obj_file)
  message("saved ", obj_file, " (", fmt(ncol(obj_f)), " cells)")
  rm(obj_f, md_all, rna_all, ctrl_counts, centroids); invisible(gc())
}

## the same cells as plain matrices and tables
f_plain <- file.path(d_filt, c("counts_filtered.RDS", "metadata_filtered.RDS", "xy_filtered.RDS", "xy_plot_filtered.RDS"))
if (make_obj || !all(file.exists(f_plain))) {
  base::saveRDS(readRDS(file.path(load_dir, "counts_unfiltered.RDS"))[keep_cells, ], f_plain[1])
  base::saveRDS(metadata[keep_cells, ], f_plain[2])
  base::saveRDS(readRDS(file.path(load_dir, "xy_unfiltered.RDS"))[keep_cells, ], f_plain[3])
  base::saveRDS(xy_plot[keep_cells, ], f_plain[4])
}

cells_after <- cells_removed[, .(sample_id = section_id, n_cells_before_QC = before_QC, n_removed = removed_any_QC,
                                 pct_removed, n_cells_after_QC = remaining)]
fwrite(cells_after, file.path(out_dir, paste0("cells_before_and_after_", qc_version$tag, "_per_section.csv")))
cells_after

## ---- transcripts before QC, removed and remaining, per section
tx_removed[, .(section_id, transcripts_before_QC = before_QC, transcripts_removed = removed_any_QC,
               pct_removed, transcripts_after_QC = remaining)]

## =============================================================================
## OTHER QCs EXPLORED: QC 03 at 100 and at 50 transcripts; every other setting as above
## (the loading step showed variable transcript counts across tissue sections; these combinations are
##  compared with the 200-transcript one to find the threshold that gives the best-quality data)
## =============================================================================
## the other QC 03 thresholds explored; QC 04 to QC 09 use exactly the flags of the combination above
other_counts <- c(100, 50)

## cells (w = 1) or transcripts (w = nCount_RNA) per section for any set of flags: flagged by each QC, removed, remaining
removed_table_for <- function(w, fl, rm) {
  rbindlist(lapply(c(section_names, "All sections"), function(s) {
    i <- if (s == "All sections") rep(TRUE, n_cells) else sec == s
    r <- data.table(section_id = s, before_QC = sum(w[i]))
    for (k in names(fl)) set(r, j = k, value = sum(w[i & fl[[k]]]))
    r[, `:=`(removed_any_QC = sum(w[i & rm]), pct_removed = round(100 * sum(w[i & rm]) / sum(w[i]), 2),
             remaining = sum(w[i & !rm]))]
  }))
}

## transcript maps of a set of flags, drawn as above (redrawn only when a flag file is newer than the maps)
draw_tx_maps <- function(sets, titles, pngs, flag_files) {
  if (all(file.exists(pngs)) && max(file.mtime(flag_files)) <= min(file.mtime(pngs))) {
    message("transcript maps in ", dirname(pngs[1]), " are newer than every flag file - not redrawn"); return(invisible(pngs))
  }
  dir.create(dirname(pngs[1]), recursive = TRUE, showWarnings = FALSE)
  shift_file <- file.path(load_dir, "slide_x_shift_for_plots.csv")     # x shift of each slide on whole-study maps
  shifts <- if (file.exists(shift_file)) fread(shift_file) else slide_shifts(md, cfg$slide_gap_mm %||% 2)
  dxs <- md[, .(slide = slide[1]), by = section_id][, dx := shifts$dx[match(slide, shifts$slide)]]
  while (dev.cur() > 1) dev.off()
  devs <- integer(length(sets))
  for (k in seq_along(sets)) {                                         # one open map per set, filled section by section
    png(png_name(pngs[k]), width = wh[1], height = wh[2], units = "in", res = dpi)
    par(mar = c(0, 0, 2.5, 0)); plot(NA, xlim = range(xy_plot[, 1]), ylim = range(xy_plot[, 2]), asp = 1, axes = FALSE, xlab = "", ylab = "")
    devs[k] <- dev.cur()
  }
  tx_n <- numeric(n_cells)
  for (s in section_names) {
    if (!file.exists(tx_prep_file(s))) { warning("no prepared transcripts for ", s); next }
    tx <- fread(tx_prep_file(s), select = c("seurat_cell", "x_global_px", "y_global_px", "target"))
    tx <- tx[!is.na(seurat_cell) & seurat_cell != "" & !grepl(cfg$control_probe_regex, target)]
    ci <- match(tx$seurat_cell, metadata$cell_id); stopifnot("transcripts of unknown cells" = !anyNA(ci))
    x <- tx$x_global_px * cfg$px_um / 1000 + dxs[section_id == s, dx]; y <- tx$y_global_px * cfg$px_um / 1000
    tx_n <- tx_n + tabulate(ci, nbins = n_cells)
    for (k in seq_along(sets)) {
      fk <- sets[[k]][ci]; dev.set(devs[k])
      points(x[!fk], y[!fk], pch = ".", col = "grey80"); points(x[fk], y[fk], pch = ".", col = "red")
    }
    message(s, ": ", fmt(nrow(tx)), " transcripts drawn"); rm(tx, ci, x, y); invisible(gc())
  }
  for (k in seq_along(sets)) {
    dev.set(devs[k]); fk <- sets[[k]]
    title(paste0(titles[k], ": ", fmt(sum(tx_n[fk])), " of ", fmt(sum(tx_n)), " transcripts (",
                 round(100 * sum(tx_n[fk]) / sum(tx_n), 2), "%)"), cex.main = 0.9)
    for (j in seq_len(nrow(sec_pos))) {
      i <- sec == sec_pos$section_id[j]
      text(sec_pos$x[j], sec_pos$y[j], pos = 3, xpd = NA, cex = 0.7, font = 2,
           labels = paste0(sec_pos$section_id[j], ": ", fmt(sum(tx_n[i & fk])), " of ", fmt(sum(tx_n[i])),
                           " (", round(100 * sum(tx_n[i & fk]) / sum(tx_n[i]), 1), "%)"))
    }
    dev.off()
  }
  invisible(pngs)
}

## filtered Seurat object and plain files of the kept cells, made as above (re-used if it holds exactly these cells,
## an object with other cells is moved to _archive_<date>)
build_filtered_for <- function(keep, out) {
  obj_f_file <- file.path(out, paste0("seurat_QC_filtered_removed_", basename(out), ".RDS"))
  d_f <- file.path(out, "03_filtered_data"); dir.create(d_f, recursive = TRUE, showWarnings = FALSE)
  make <- TRUE
  if (file.exists(obj_f_file)) {
    if (identical(colnames(readRDS(obj_f_file)), keep)) {
      make <- FALSE; message(basename(obj_f_file), ": found with exactly these cells - not remade")
    } else {
      arch <- file.path(out, paste0("_archive_", format(Sys.time(), "%Y%m%d_%H%M%S"))); dir.create(arch)
      stopifnot(file.rename(obj_f_file, file.path(arch, basename(obj_f_file))))
      message("an earlier object with other cells was moved to ", arch)
    }
  }
  if (make) {
    suppressPackageStartupMessages({ library(Seurat); library(SeuratObject) })
    stopifnot("seurat_with_sections.RDS not in the loading folder" = file.exists(file.path(load_dir, "seurat_with_sections.RDS")))
    obj <- readRDS(file.path(load_dir, "seurat_with_sections.RDS"))
    stopifnot("cells of seurat_with_sections.RDS differ from the metadata" = identical(colnames(obj), metadata$cell_id))
    obj$condition <- cfg$condition
    obj$sample_id <- unname(as.character(obj$section_id))
    md_all  <- obj[[]]
    rna_all <- get_counts(obj, "RNA")
    ctrl_counts <- lapply(setNames(nm = setdiff(SeuratObject::Assays(obj), "RNA")), function(a) get_counts(obj, a))
    centroids <- lapply(setNames(nm = SeuratObject::Images(obj)), function(im) SeuratObject::GetTissueCoordinates(obj[[im]], which = "centroids"))
    rm(obj); invisible(gc())
    obj_f <- build_filtered_object(NULL, keep, md_all, ctrl_counts, rna_all, centroids)   # checks counts and metadata inside
    base::saveRDS(obj_f, obj_f_file)
    message("saved ", obj_f_file, " (", fmt(ncol(obj_f)), " cells)")
    rm(obj_f, md_all, rna_all, ctrl_counts, centroids); invisible(gc())
  }
  f_p <- file.path(d_f, c("counts_filtered.RDS", "metadata_filtered.RDS", "xy_filtered.RDS", "xy_plot_filtered.RDS"))
  if (make || !all(file.exists(f_p))) {
    base::saveRDS(readRDS(file.path(load_dir, "counts_unfiltered.RDS"))[keep, ], f_p[1])
    base::saveRDS(metadata[keep, ], f_p[2])
    base::saveRDS(readRDS(file.path(load_dir, "xy_unfiltered.RDS"))[keep, ], f_p[3])
    base::saveRDS(xy_plot[keep, ], f_p[4])
  }
  obj_f_file
}

## one combination: QC 03 at n transcripts, QC 04 to QC 09 as above; every step from QC 03 to the filtered data
explore_qc03 <- function(n) {
  tag  <- sub("200counts$", paste0(n, "counts"), qc_version$tag)    # e.g. ..._100counts
  lab  <- paste0("QC03_low_counts_", n)
  d03n <- file.path(qc_root, lab)                                   # QC 03 flag and plots at this threshold
  out  <- file.path(cfg$paths$qc_counts_dir, tag)                    # its own folder, next to the 200-transcript folder
  ## QC 03 at n transcripts
  f03n_file <- file.path(d03n, paste0("flag_low_counts_", n, ".RDS"))
  f03n <- read_or_save(f03n_file, metadata$nCount_RNA < n)
  save_png(function() {
    par(mfrow = gd, mar = c(4.5, 4.5, 4, 1), oma = c(0, 0, 2.5, 0))
    for (s in section_names) {
      i <- sec == s
      hist(log2(pmax(metadata$nCount_RNA[i], 1)), breaks = 100, col = "grey75", border = NA,
           xlab = "log2(transcripts per cell)", ylab = "cells",
           main = paste0(s, ": ", fmt(sum(f03n[i])), " of ", fmt(sum(i)), " flagged (", round(100 * mean(f03n[i]), 1), "%)"), cex.main = 0.95)
      abline(v = log2(n), col = "red", lwd = 2)
    }
    mtext(paste0("QC 03: transcripts per cell; red line = ", n, " transcripts"), outer = TRUE, font = 2)
  }, file.path(d03n, "01_hist_log2_transcripts_per_section.png"), 5 * gd[2], 9, dpi)
  flag_maps(f03n, d03n, lab, paste0("QC 03: cells with fewer than ", n, " transcripts"))
  ## the flags of this combination
  fl   <- c(setNames(list(f03n), lab), flags[-1])
  rm_n <- Reduce(`|`, fl)                                           # flagged by ANY QC of the combination
  ## transcript maps: QC 03 at n, and all QCs combined (the maps of QC 04 to QC 09 are the ones above)
  pngs <- file.path(out, "01_transcripts_in_flagged_cells", c(paste0("01_transcripts_", lab, ".png"), "08_transcripts_all_QCs_combined.png"))
  draw_tx_maps(list(f03n, rm_n),
               c(paste0("QC 03: low transcript counts (< ", n, ") - transcripts of flagged cells"), paste0("Transcripts removed with the cells of ", tag)),
               pngs, c(f03n_file, qc_info$flag_file[-1]))
  ## combining flags
  d_c <- file.path(out, "02_combined_flags"); dir.create(d_c, recursive = TRUE, showWarnings = FALSE)
  fm_n    <- do.call(cbind, fl)
  combo_n <- apply(fm_n, 1, function(r) paste(colnames(fm_n)[r], collapse = "&"))
  cq <- data.table(cell_id = metadata$cell_id, section_id = sec, nCount_RNA = metadata$nCount_RNA, as.data.table(fl),
                   n_QCs = rowSums(fm_n), QCs_flagged = gsub("&", "; ", combo_n), removed = rm_n)
  fwrite(cq, file.path(d_c, "all_cells_with_QC_flags.csv"))
  cr <- removed_table_for(rep(1, n_cells), fl, rm_n)
  tr <- removed_table_for(metadata$nCount_RNA, fl, rm_n)
  fwrite(cr, file.path(d_c, "cells_removed_per_QC_per_section.csv"))
  fwrite(tr, file.path(d_c, "transcripts_removed_per_QC_per_section.csv"))
  upset_cells(lapply(fl, function(f) metadata$cell_id[f]), file.path(d_c, "01_upset_cells.png"))
  upset_tx(data.table(combo = combo_n[rm_n], N = metadata$nCount_RNA[rm_n])[, .(N = sum(N)), by = combo], file.path(d_c, "02_upset_transcripts.png"))
  fwrite(cq[removed == TRUE, .(n_cells = .N, n_transcripts = sum(nCount_RNA)), by = QCs_flagged][order(-n_cells)],
         file.path(d_c, "cells_and_transcripts_per_QC_combination.csv"))
  save_png(function() draw_flag_slide(rm_n, xy_plot, sec, sec_pos, paste0("Cells removed by ", tag), "removed"),
           file.path(d_c, "03_removed_cells_on_slide.png"), wh[1], wh[2], dpi)
  save_png(function() draw_flag_grid(rm_n, xy_plot, sec, section_names, paste0("Cells removed by ", tag), "removed"),
           file.path(d_c, "04_removed_cells_per_section_grid.png"), 5 * gd[2], 10, dpi)
  save_flag_per_section(rm_n, xy_plot, sec, section_names, file.path(d_c, "per_tissue_section"), "removed_cells", tag, "removed", dpi)
  ## removing the flagged cells and their transcripts
  obj_n <- build_filtered_for(metadata$cell_id[!rm_n], out)
  ca <- cr[, .(sample_id = section_id, n_cells_before_QC = before_QC, n_removed = removed_any_QC, pct_removed, n_cells_after_QC = remaining)]
  fwrite(ca, file.path(out, paste0("cells_before_and_after_", tag, "_per_section.csv")))
  list(n = n, tag = tag, lab = lab, f03 = f03n, d03 = d03n, out = out, d_comb = d_c, tx_png = pngs,
       cells_removed = cr, tx_removed = tr, cells_after = ca, obj_file = obj_n)
}

other <- lapply(other_counts, explore_qc03)
names(other) <- other_counts

## ---- QC03_04_05_06_07_08_09_100counts
qc_table(other[["100"]]$f03)
other[["100"]]$cells_removed
other[["100"]]$tx_removed
other[["100"]]$cells_after
other[["100"]]$tx_removed[, .(section_id, transcripts_before_QC = before_QC, transcripts_removed = removed_any_QC,
                            pct_removed, transcripts_after_QC = remaining)]

## ---- QC03_04_05_06_07_08_09_50counts
qc_table(other[["50"]]$f03)
other[["50"]]$cells_removed
other[["50"]]$tx_removed
other[["50"]]$cells_after
other[["50"]]$tx_removed[, .(section_id, transcripts_before_QC = before_QC, transcripts_removed = removed_any_QC,
                            pct_removed, transcripts_after_QC = remaining)]

## ---- comparison of the three QC 03 thresholds
## the three QC 03 thresholds side by side, per tissue section (QC 04 to QC 09 identical in all three)
d_cmp <- file.path(cfg$paths$qc_counts_dir, "QC03_threshold_comparison"); dir.create(d_cmp, recursive = TRUE, showWarnings = FALSE)
runs <- c(list(list(n = qc_version$qc03_count, cells_removed = cells_removed, tx_removed = tx_removed)), other)
qc03_compare <- rbindlist(lapply(runs, function(r) data.table(
  section_id = r$cells_removed$section_id, QC03_threshold = r$n,
  cells_before_QC = r$cells_removed$before_QC, cells_flagged_QC03 = r$cells_removed[[2 + 1]],
  cells_removed_any_QC = r$cells_removed$removed_any_QC, pct_cells_removed = r$cells_removed$pct_removed,
  cells_remaining = r$cells_removed$remaining, pct_transcripts_removed = r$tx_removed$pct_removed,
  transcripts_remaining = r$tx_removed$remaining)))
qc03_compare <- qc03_compare[order(match(section_id, c(section_names, "All sections")), -QC03_threshold)]
fwrite(qc03_compare, file.path(d_cmp, "QC03_200_100_50_cells_and_transcripts_removed_per_section.csv"))
p_cmp <- ggplot(qc03_compare[section_id != "All sections"],
                aes(factor(section_id, levels = section_names), pct_cells_removed, fill = factor(QC03_threshold, levels = c(200, 100, 50)))) +
  geom_col(position = position_dodge(width = 0.8), width = 0.75) +
  geom_text(aes(label = round(pct_cells_removed, 1)), position = position_dodge(width = 0.8), vjust = -0.3, size = 3) +
  scale_fill_manual(values = c(`200` = "#B2182B", `100` = "#EF8A62", `50` = "#67A9CF"), name = "QC 03 threshold\n(transcripts)") +
  theme_minimal() + labs(x = NULL, y = "cells removed by any QC (%)", title = "Cells removed per tissue section",
                         subtitle = "QC 03 at 200, 100 and 50 transcripts; QC 04 to QC 09 unchanged")
gsave(p_cmp, file.path(d_cmp, "01_pct_cells_removed_per_section.png"), max(8, 2 + 1.6 * length(section_names)), 6, dpi)
qc03_compare

message("Quality control done: ", fmt(sum(!removed)), " of ", fmt(n_cells), " cells kept (", qc_version$tag, ") -> ", out_dir)
message("Other QCs explored: ", paste(vapply(other, function(o) o$out, ""), collapse = " | "))
