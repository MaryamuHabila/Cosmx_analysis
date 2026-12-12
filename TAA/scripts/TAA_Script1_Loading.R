## =============================================================================
## TAA_Script1_Loading.R - data loading and pre-QC exploration
## Lives in: Cosmx_analysis/Scripts_TAA_Final_Dec_2026/TAA_Script1_Loading.R
## =============================================================================
## Same code as the workbook page "Data loading and pre-QC exploration" (Steps 1-10).
## Reads the AtoMx export, checks it, finds the tissue sections (DBSCAN finds 5 groups; the group
## S1_sec04 holding two pieces is split, giving 6), names them S1_sec01 ... S1_sec06 in reading
## order, summarises each section / FOV / slide and the transcript-count bands, draws the maps, and
## saves what the quality-control scripts read. No cell is removed.
##
## Needs, in the same folder: config_TAA.yaml (paths, settings) and functions_TAA.R
## Writes to: paths: load_dir in config_TAA.yaml (Loading_TAA/); results made with other sections
##            are first moved to Loading_TAA_archive_... (nothing deleted)
## RUN: step by step (Cmd+Enter), or  source("TAA_Script1_Loading.R", echo = TRUE)
##      (echo = TRUE prints the tables, as on the workbook page)
## NEXT: TAA_Script2_QC_03_to_09.R (TAA_Script4_transcript_bands_xy.R any time after this one)
## =============================================================================



## =============================================================================
## SET-UP: packages, configuration file, helper functions, output folders, section-naming rules
## =============================================================================
suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(Matrix); library(data.table)
  library(dbscan); library(ggplot2); library(yaml)
})

## folder holding config_TAA.yaml and functions_TAA.R
script_dir <- "/Users/maryamuhabilausman/Desktop/Cosmx_analysis/Scripts_TAA_Final_Dec_2026"   # <- change here
cfg <- read_yaml(file.path(script_dir, "config_TAA.yaml"), fileEncoding = "UTF-8")
source(file.path(script_dir, "functions_TAA.R"))
if (!exists("%||%", mode = "function")) `%||%` <- function(a, b) if (is.null(a)) b else a

## stop at once if functions_TAA.R is an older version
need_fun <- c("export_files", "slide_of_cell", "slide_shifts", "get_counts", "fmt", "gsave",
              "find_sections_per_slide", "split_section", "sections_signature", "archive_if_sections_changed",
              "hull_area_mm2", "assign_tx_band", "tx_band_labels", "plot_tx_bands")
miss_fun <- need_fun[!vapply(need_fun, exists, logical(1), mode = "function")]
if (length(miss_fun)) stop("functions_TAA.R does not define: ", paste(miss_fun, collapse = ", "))

## output folders (made in Step 6, after results of other tissue sections are moved aside)
output_dir <- cfg$paths$load_dir
dpi        <- cfg$plot_dpi %||% 300
dir_plots  <- file.path(output_dir, "spatial_plots")
plot_dirs  <- setNames(file.path(dir_plots, c("01_sections", "02_FOV_mean_transcripts", "03_cell_transcripts",
                                              "04_FOV_median_transcripts")),
                       c("sections", "fov_mean", "cell", "fov_median"))

## median as a number: median() of an integer column is integer for odd-sized groups and double for
## even-sized ones, which data.table refuses to combine in grouped summaries
med <- function(x) as.numeric(stats::median(x, na.rm = TRUE))

## section names: S1_sec01, S1_sec02 ... in reading order (rows top to bottom, left to right within a row)
order_sections_reading <- function(cen, row_gap_mm = 3) {
  cen <- as.data.table(copy(cen))
  setorder(cen, slide, -y)
  cen[, row := cumsum(c(TRUE, abs(diff(y)) > row_gap_mm)), by = slide]
  setorder(cen, slide, row, x)
  cen[, reading_order := seq_len(.N), by = slide]
  cen[, col_in_row := rowid(slide, row)]
  cen[]
}
write_mapping_template <- function(map_dt, path) {
  lines <- c("## Paste this block into config_TAA.yaml under  sections:  and replace the",
             "## names on the right with the real sample / patient IDs.",
             "section_name_mapping:",
             sprintf("  %s: %s        # %s, n = %s cells",
                     map_dt$section_positional, map_dt$section_positional,
                     map_dt$position, format(map_dt$n, big.mark = ",")))
  writeLines(lines, path)
  invisible(path)
}
## section names in natural order: S1_sec02 before S1_sec10, AAA2 before AAA38 (text first, then the trailing number)
section_order <- function(x) {
  u <- unique(as.character(x)); u <- u[!is.na(u)]
  num <- suppressWarnings(as.numeric(sub("^.*?([0-9]+)$", "\\1", u, perl = TRUE)))
  num[!grepl("[0-9]$", u)] <- NA_real_
  u[order(sub("[0-9]+$", "", u), num, u)]
}


## =============================================================================
## STEP 1: Read the AtoMx export
## =============================================================================
if (!dir.exists(cfg$paths$export_dir)) {                       # export moved: the single folder in <results_root>/00_AtoMx_export
  cand <- list.dirs(file.path(cfg$paths$results_root, "00_AtoMx_export"), recursive = FALSE)
  if (length(cand) == 1) cfg$paths$export_dir <- cand
}
message("AtoMx export: ", cfg$paths$export_dir)
stopifnot("export folder not found - set paths: export_dir in config_TAA.yaml" = dir.exists(cfg$paths$export_dir))
files <- export_files(cfg$paths$export_dir)
print(lapply(files, basename))                                 # what the export holds

seurat_file <- cfg$paths$seurat_file %||% files$seurat[1]
if (!is.null(seurat_file) && !is.na(seurat_file) && file.exists(seurat_file)) {
  message("reading ", seurat_file)
  obj <- readRDS(seurat_file)
} else {
  message("no seuratObject*.RDS in the export: building the object from the flat files")
  obj <- build_seurat_from_flatfiles(files, cfg$px_um, cfg$control_probe_regex)
}
stopifnot(inherits(obj, "Seurat"))

## the AtoMx object was saved with an older SeuratObject: its images (FOV objects) lack slots the installed
## version expects, so saving fails. UpdateSeuratObject() adds them; counts, metadata and positions are unchanged.
old_slots <- function(o) any(vapply(o@images, function(f)
  !all(vapply(methods::slotNames(class(f)), function(s) methods::.hasSlot(f, s), logical(1))), logical(1)))
if (old_slots(obj)) {
  message("image objects come from an older SeuratObject - running UpdateSeuratObject()")
  obj <- SeuratObject::UpdateSeuratObject(obj)
  stopifnot("UpdateSeuratObject did not add the missing image slots" = !old_slots(obj))
}

## ---- what the object holds
obj
SeuratObject::Assays(obj)
SeuratObject::Images(obj)
head(SeuratObject::Cells(obj))
colnames(obj[[]])


## =============================================================================
## STEP 2: Check that the object holds everything later steps need
## =============================================================================
missing_assays <- setdiff(cfg$required_assays, SeuratObject::Assays(obj))
if (length(missing_assays)) stop("Missing assay(s): ", paste(missing_assays, collapse = ", "))

md0 <- obj[[]]
if (!"cell_id" %in% names(md0)) obj$cell_id <- SeuratObject::Cells(obj)      # AtoMx usually has it
if (!"Area" %in% names(md0) && "Area.um2" %in% names(md0)) {                 # QC 04 needs pixels
  obj$Area <- obj$Area.um2 / cfg$px_um^2; message("Area (px) computed from Area.um2")
}
if (!"SplitRatioToLocal" %in% names(md0)) warning("no SplitRatioToLocal column: QC 07 (FOV border) will flag NO cells")
missing_md <- setdiff(setdiff(cfg$required_metadata, "SplitRatioToLocal"), colnames(obj[[]]))
if (length(missing_md)) stop("Missing metadata column(s): ", paste(missing_md, collapse = ", "))
stopifnot(!anyDuplicated(obj$cell_id), identical(SeuratObject::Cells(obj), unname(obj$cell_id)))
message("All checks passed.")


## =============================================================================
## STEP 3: Count slides, cells and FOVs, and compare with AtoMx
## =============================================================================
obj$slide <- slide_of_cell(SeuratObject::Cells(obj))                         # "S1", "S2" ...
name_col <- cfg$slide_name_column %||% intersect(c("Run_Tissue_name", "tissue", "slide_ID", "Run_name"), colnames(obj[[]]))[1]
obj$slide_name <- if (!is.na(name_col)) as.character(obj[[name_col]][, 1]) else obj$slide
slide_tab <- as.data.table(obj[[c("slide", "slide_name", "fov")]])[, .(n_cells = .N, n_fov = uniqueN(fov),
                                                                       slide_names = paste(unique(slide_name), collapse = ", ")), by = slide]
slide_tab
n_fov_study <- sum(slide_tab$n_fov)
message(nrow(slide_tab), " slide(s), ", fmt(ncol(obj)), " cells, ", n_fov_study, " FOVs (AtoMx: ",
        cfg$expected_n_fov, " FOVs, ", fmt(cfg$expected_n_cells), " cells)")
if (!is.null(cfg$expected_n_fov) && n_fov_study != cfg$expected_n_fov) warning("FOVs: ", n_fov_study, " found, ", cfg$expected_n_fov, " expected")
if (!is.null(cfg$expected_n_cells) && ncol(obj) != cfg$expected_n_cells) message("cells: ", fmt(ncol(obj)), " (AtoMx reported ", fmt(cfg$expected_n_cells), ")")

## slides side by side for whole-study plots
shifts <- slide_shifts(as.data.table(obj[[c("slide", "x_slide_mm")]]), cfg$slide_gap_mm)
obj$x_plot_mm <- obj$x_slide_mm + shifts$dx[match(obj$slide, shifts$slide)]
obj$y_plot_mm <- obj$y_slide_mm


## =============================================================================
## STEP 4: Extract the count matrices and check them
## =============================================================================
counts           <- t(get_counts(obj, "RNA"))                                # cells x genes
negprobes_counts <- t(get_counts(obj, "negprobes"))
falsecode_counts <- t(get_counts(obj, "falsecode"))
dim(counts); dim(negprobes_counts); dim(falsecode_counts)
1 - nnzero(counts) / prod(dim(counts))                                       # fraction of zeros

xy <- as.matrix(obj[[c("x_slide_mm", "y_slide_mm")]]); colnames(xy) <- c("x_mm", "y_mm")
xy_plot <- as.matrix(obj[[c("x_plot_mm", "y_plot_mm")]]); colnames(xy_plot) <- c("x_mm", "y_mm")
stopifnot(all(is.finite(xy)))

stopifnot(identical(rownames(counts), SeuratObject::Cells(obj)), identical(rownames(negprobes_counts), SeuratObject::Cells(obj)),
          identical(rownames(falsecode_counts), SeuratObject::Cells(obj)), identical(rownames(xy), SeuratObject::Cells(obj)))
stopifnot("RNA totals differ from nCount_RNA"             = all(rowSums(counts) == obj$nCount_RNA),
          "negprobe totals differ from nCount_negprobes"  = all(rowSums(negprobes_counts) == obj$nCount_negprobes),
          "falsecode totals differ from nCount_falsecode" = all(rowSums(falsecode_counts) == obj$nCount_falsecode))
message("Integrity checks passed: identities and per-cell totals match.")

obj$negmean       <- obj$nCount_negprobes / ncol(negprobes_counts)           # per-probe mean background
obj$falsecodemean <- obj$nCount_falsecode / ncol(falsecode_counts)
summary(obj$negmean); summary(obj$falsecodemean)


## =============================================================================
## STEP 5: Check the cell positions
## =============================================================================
img_names <- SeuratObject::Images(obj); print(img_names)                     # one image per slide
centroids_df <- rbindlist(lapply(img_names, function(im)
  as.data.table(SeuratObject::GetTissueCoordinates(obj[[im]], which = "centroids"))[, image := im]), fill = TRUE)
cen_ok <- isTRUE(all.equal(centroids_df$x, xy[centroids_df$cell, "x_mm"], check.attributes = FALSE)) &&
  isTRUE(all.equal(centroids_df$y, xy[centroids_df$cell, "y_mm"], check.attributes = FALSE))
message("centroids = x_slide_mm / y_slide_mm: ", cen_ok)

fov_positions_flat <- if (length(files$fovpos)) rbindlist(lapply(files$fovpos, function(f) fread(f)[, file := basename(f)]), fill = TRUE) else NULL
if (!is.null(fov_positions_flat)) head(fov_positions_flat)


## =============================================================================
## STEP 6: Find, split and name the tissue sections
## =============================================================================
sc <- cfg$sections %||% list()

## 1. DBSCAN on cell positions, separately on each slide -> section1, section2 ...
grp <- find_sections_per_slide(as.data.table(obj[[c("slide", "x_slide_mm", "y_slide_mm")]]), sc$eps_mm, sc$min_pts)
message("DBSCAN found ", uniqueN(grp), " groups of cells")

## 2. names in reading order: S1_sec01, S1_sec02 ... (S1 = slide 1)
pos <- data.table(x = obj$x_plot_mm, y = obj$y_plot_mm, slide = obj$slide)
name_in_reading_order <- function(g) {
  o <- order_sections_reading(pos[, .(x = mean(x), y = mean(y), n = .N), by = .(g = g, slide)], sc$row_gap_mm %||% 3)
  o[, name := sprintf("%s_sec%02d", slide, reading_order)]
  o$name[match(g, o$g)]
}
before_split <- name_in_reading_order(grp)

## 3. a DBSCAN group holding two tissue pieces (sections: split_sections) is split in two
splits <- sc$split_sections %||% list(); split_cells <- list()
for (nm in names(splits)) {
  sp <- splits[[nm]]; i <- which(before_split == nm)
  if (!length(i)) stop("sections: split_sections names ", nm, ", which is not a DBSCAN group (",
                       paste(sort(unique(before_split)), collapse = ", "), ")")
  r <- split_section(obj$x_slide_mm[i], obj$y_slide_mm[i], n_parts = sp$n_parts %||% 2, method = sp$method %||% "gap",
                     eps_max = sc$eps_mm, eps_min = sp$eps_min_mm %||% 0.3, min_part_frac = sp$min_part_frac %||% 0.05,
                     line = unlist(sp$line))
  grp[i] <- paste0(grp[i], "_piece", r$part)
  split_cells[[nm]] <- i
  message(nm, " split into ", max(r$part), " pieces (method ", sp$method %||% "gap",
          if (!is.na(r$eps_split)) paste0(", pieces separate at eps ", r$eps_split, " mm"), ")")
}
n_sec <- uniqueN(grp)
message(n_sec, " tissue sections")
if (!is.null(sc$expected_n_sections) && n_sec != sc$expected_n_sections)
  stop("Expected ", sc$expected_n_sections, " tissue sections, found ", n_sec, " - check sections: split_sections in config_TAA.yaml")

## 4. final names: all sections again in reading order; sample names from the configuration file where given
sid <- name_in_reading_order(grp)
pd  <- as.data.table(obj[[c("x_plot_mm", "y_plot_mm", "slide")]])[, `:=`(section_positional = sid, dbscan_group = grp)]
ord <- order_sections_reading(pd[, .(x = mean(x_plot_mm), y = mean(y_plot_mm), n = .N),
                                 by = .(section_positional, dbscan_group, slide)], sc$row_gap_mm %||% 3)
ord[, position := sprintf("row %d, %d from the left", row, col_in_row)]
mapping <- setNames(ord$section_positional, ord$section_positional)
cfg_map <- unlist(sc$section_name_mapping)
if (length(cfg_map)) {
  hit <- intersect(trimws(names(cfg_map)), names(mapping))
  mapping[hit] <- trimws(as.character(cfg_map[hit]))
}
ord[, `:=`(section_id = unname(mapping[section_positional]),
           name_source = ifelse(section_positional %in% names(cfg_map), "config", "reading order"))]
obj$section_id <- unname(mapping[sid])
stopifnot("section_id has NA" = !anyNA(obj$section_id))

## 5. results made with other tissue sections (the earlier 5-section run) are moved aside, then the folders are made
archive_if_sections_changed(output_dir, sections_signature(SeuratObject::Cells(obj), obj$section_id), n_sec)
for (d in c(output_dir, plot_dirs)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
write_mapping_template(ord, file.path(output_dir, "section_name_mapping_template.yaml"))
fwrite(ord, file.path(output_dir, "section_name_audit.csv"))

section_names <- section_order(obj$section_id)
ord[, .(section = section_id, DBSCAN_group = dbscan_group, position, n_cells = n, name_source)]

## ---- map of the tissue sections
lab <- pd[, .(x = mean(x_plot_mm), y = max(y_plot_mm), n = .N), by = .(section_positional, dbscan_group)]
lab[, label := paste0(mapping[section_positional], " (", sub("_piece", ", piece ", sub("section", "section ", dbscan_group)), ")\n",
                      fmt(n), " cells")]
pd[, section_id := factor(mapping[section_positional], levels = section_names)]
p_sections <- ggplot(pd, aes(x_plot_mm, y_plot_mm, colour = section_id)) +
  geom_point(size = 0.05, alpha = 0.4) +
  geom_label(data = lab, aes(x, y, label = label), inherit.aes = FALSE,
             size = 3, vjust = -0.15, lineheight = 0.9, fontface = "bold") +
  scale_x_continuous(expand = expansion(mult = 0.15)) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.12))) +
  coord_fixed(clip = "off") + theme_minimal() + theme(legend.position = "none") +
  labs(title = paste0(length(section_names), " tissue sections"), subtitle = cfg$sample_label,
       x = "x (mm)", y = "y (mm)")
gsave(p_sections, file.path(plot_dirs[["sections"]], "section_overview_plot.png"), 9, 10, dpi)
p_sections

## ---- close-up of the split group
for (nm in names(split_cells)) {
  i <- split_cells[[nm]]
  d <- data.table(x = obj$x_slide_mm[i], y = obj$y_slide_mm[i], section_id = obj$section_id[i])
  n <- d[, .N, by = section_id][order(section_id)]
  p_split <- ggplot(d, aes(x, y, colour = section_id)) + geom_point(size = 0.15, shape = 16) +
    scale_colour_discrete(breaks = n$section_id, labels = paste0(n$section_id, " (n = ", fmt(n$N), ")")) +
    guides(colour = guide_legend(override.aes = list(size = 4))) + coord_fixed() + theme_bw() +
    labs(title = paste0("DBSCAN group ", nm, " of the 5-section run, split into ", paste(n$section_id, collapse = " and ")),
         x = "x (mm)", y = "y (mm)", colour = NULL)
  gsave(p_split, file.path(plot_dirs[["sections"]], paste0("split_check_", paste(n$section_id, collapse = "_"), ".png")), 8, 6, dpi)
  print(p_split)
}


## =============================================================================
## STEP 7: Summarise each section, FOV and slide
## =============================================================================
md <- as.data.table(obj[[c("cell_id", "slide", "section_id", "fov", "x_slide_mm", "y_slide_mm", "x_plot_mm", "y_plot_mm",
                           "Area", "nCount_RNA", "nFeature_RNA", "negmean", "falsecodemean")]])
md[, Area.um2 := if ("Area.um2" %in% colnames(obj[[]])) obj[[]][md$cell_id, "Area.um2"] else Area * cfg$px_um^2]

for (sec in section_names)
  message(sec, ": ", fmt(sum(md$section_id == sec)), " cells, ", uniqueN(md[section_id == sec, fov]), " FOVs")

fov_multi <- md[, .(n_sections = uniqueN(section_id)), by = .(slide, fov)][n_sections > 1]
if (nrow(fov_multi)) { warning("FOVs spanning > 1 section:"); print(fov_multi) }

fov_summary <- md[, .(n_cells = .N, total_transcripts = sum(nCount_RNA),
                      mean_tx_per_cell = mean(nCount_RNA), median_tx_per_cell = med(nCount_RNA),
                      median_cell_area_um2 = med(Area.um2),
                      fov_x_min_mm = min(x_slide_mm), fov_x_max_mm = max(x_slide_mm),
                      fov_y_min_mm = min(y_slide_mm), fov_y_max_mm = max(y_slide_mm),
                      fov_x_centre_mm = mean(range(x_slide_mm)), fov_y_centre_mm = mean(range(y_slide_mm))),
                  by = .(slide, section_id, fov)][order(slide, section_id, fov)]
cells_per_fov_per_section <- dcast(fov_summary, slide + fov ~ section_id, value.var = "n_cells", fill = 0)

section_summary <- md[, .(slide = slide[1], n_fov = uniqueN(fov), n_cells = .N, total_transcripts = sum(nCount_RNA),
                          median_tx_per_cell = med(nCount_RNA), median_genes_per_cell = med(nFeature_RNA),
                          median_cell_area_um2 = med(Area.um2),
                          tissue_area_hull_mm2 = hull_area_mm2(x_slide_mm, y_slide_mm),
                          mean_negmean = mean(negmean), mean_falsecodemean = mean(falsecodemean)),
                      by = section_id][order(slide, section_id)]
section_summary[, cells_per_mm2 := round(n_cells / tissue_area_hull_mm2)]
slide_summary <- md[, .(n_sections = uniqueN(section_id), n_fov = uniqueN(fov), n_cells = .N,
                        total_transcripts = sum(nCount_RNA), median_tx_per_cell = med(nCount_RNA)), by = slide]

## ---- per section
section_summary[match(section_names, section_id)]

## ---- per slide
slide_summary

## ---- per FOV (first 10 rows)
head(fov_summary[, .(slide, section_id, fov, n_cells, total_transcripts, mean_tx_per_cell,
                     median_tx_per_cell, median_cell_area_um2)], 10)


## =============================================================================
## STEP 8: Count cells and FOVs per transcript-count band
## =============================================================================
tx_breaks <- unlist(cfg$transcript_bands$breaks); tx_colours <- unlist(cfg$transcript_bands$colours)
md[, band := assign_tx_band(nCount_RNA, tx_breaks)]
band_cells <- dcast(rbind(md[, .N, by = .(section_id, band)], md[, .(section_id = "All sections", N = .N), by = band]),
                    section_id ~ band, value.var = "N", fill = 0, drop = FALSE)
band_cells_pct <- copy(band_cells)
lv <- levels(md$band)
band_cells_pct[, (lv) := lapply(.SD, function(v) round(100 * v / rowSums(band_cells[, ..lv]), 2)), .SDcols = lv]
fov_summary[, `:=`(band_mean = assign_tx_band(mean_tx_per_cell, tx_breaks), band_median = assign_tx_band(median_tx_per_cell, tx_breaks))]
band_fov <- function(col) dcast(rbind(fov_summary[, .N, by = c("section_id", col)],
                                      fov_summary[, .(section_id = "All sections", N = .N), by = col]),
                                as.formula(paste("section_id ~", col)), value.var = "N", fill = 0, drop = FALSE)
band_fov_mean <- band_fov("band_mean"); band_fov_median <- band_fov("band_median")
fwrite(band_cells,      file.path(output_dir, "pre_QC_transcript_bands_cells_per_section.csv"))
fwrite(band_cells_pct,  file.path(output_dir, "pre_QC_transcript_bands_pct_cells_per_section.csv"))
fwrite(band_fov_mean,   file.path(output_dir, "pre_QC_transcript_bands_FOVs_by_FOV_mean.csv"))
fwrite(band_fov_median, file.path(output_dir, "pre_QC_transcript_bands_FOVs_by_FOV_median.csv"))

## ---- cells per band
band_cells

## ---- % of cells per band
band_cells_pct

## ---- FOVs per band (FOV mean)
band_fov_mean

## ---- FOVs per band (FOV median)
band_fov_median


## =============================================================================
## STEP 9: Maps for visual checks
## =============================================================================

## ---- FOVs of each section
md[, section_id := factor(section_id, levels = section_names)]
for (sec in section_names) {
  d <- md[section_id == sec]; fl <- fov_summary[section_id == sec]
  p <- ggplot(d, aes(x_slide_mm, y_slide_mm, colour = factor(fov))) + geom_point(size = 0.1, alpha = 0.5, show.legend = FALSE) +
    geom_text(data = fl, aes(fov_x_centre_mm, fov_y_centre_mm, label = fov), colour = "black", size = 2.5) +
    coord_fixed() + theme_minimal() + labs(title = paste0(sec, " - ", fmt(nrow(d)), " cells, ", nrow(fl), " FOVs"), x = "x (mm)", y = "y (mm)")
  gsave(p, file.path(plot_dirs[["sections"]], paste0(sec, "_spatial_by_fov.png")), 7, 7, dpi)
}

## ---- transcript-count bands, section by section
for (sec in section_names) {
  plot_tx_bands(md, fov_summary, sec, "fov", "mean", tx_breaks, tx_colours, dpi,
                file.path(plot_dirs[["fov_mean"]], paste0(sec, "_FOV_mean_transcripts.png")))
  plot_tx_bands(md, fov_summary, sec, "cell", breaks = tx_breaks, colours = tx_colours, dpi = dpi,
                output_file = file.path(plot_dirs[["cell"]], paste0(sec, "_cell_transcripts.png")))
  plot_tx_bands(md, fov_summary, sec, "fov", "median", tx_breaks, tx_colours, dpi,
                file.path(plot_dirs[["fov_median"]], paste0(sec, "_FOV_median_transcripts.png")))
}

## ---- transcript-count bands, whole study
cen_sec <- md[, .(x = mean(x_plot_mm), y = mean(y_plot_mm), n = .N), by = .(section_id, slide)]
labs4 <- tx_band_labels(tx_breaks); cols4 <- setNames(tx_colours, labs4)
md_f <- merge(md, fov_summary[, .(slide, section_id, fov, band_mean, band_median)], by = c("slide", "section_id", "fov"))
for (k in list(c("band", "cells: own nCount_RNA", "03_cell_transcripts"),
               c("band_mean", "FOV MEAN transcripts per cell", "02_FOV_mean_transcripts"),
               c("band_median", "FOV MEDIAN transcripts per cell", "04_FOV_median_transcripts"))) {
  n_tab <- if (k[1] == "band") table(md$band) else table(fov_summary[[k[1]]])
  n_val <- as.integer(n_tab[labs4]); n_val[is.na(n_val)] <- 0L
  unit  <- if (k[1] == "band") "cells" else "FOVs"
  p <- ggplot(md_f[sample(.N)], aes(x_plot_mm, y_plot_mm, colour = .data[[k[1]]])) + geom_point(size = 0.1, shape = 16) +
    geom_text(data = cen_sec, aes(x, y, label = section_id), inherit.aes = FALSE, fontface = "bold", size = 4) +
    scale_colour_manual(values = cols4, labels = paste0(labs4, "  (n = ", fmt(n_val), " ", unit, ")"),
                        drop = FALSE, name = "Transcripts\nper cell") +
    guides(colour = guide_legend(override.aes = list(size = 4))) + coord_fixed() + theme_minimal() +
    labs(title = paste0("Before QC: ", k[2]), subtitle = cfg$sample_label, x = "x (mm)", y = "y (mm)")
  gsave(p, file.path(plot_dirs[[ifelse(k[1] == "band", "cell", ifelse(k[1] == "band_mean", "fov_mean", "fov_median"))]],
                     paste0("00_all_sections_", k[3], ".png")), 12, 9, dpi)
}


## =============================================================================
## STEP 10: Save everything the quality-control step needs
## =============================================================================
md_save <- obj[[]]; stopifnot(identical(rownames(md_save), md_save$cell_id))
base::saveRDS(counts,           file.path(output_dir, "counts_unfiltered.RDS"))
base::saveRDS(negprobes_counts, file.path(output_dir, "negprobes_unfiltered.RDS"))
base::saveRDS(falsecode_counts, file.path(output_dir, "falsecode_unfiltered.RDS"))
base::saveRDS(md_save,          file.path(output_dir, "metadata_unfiltered.RDS"))
base::saveRDS(xy,               file.path(output_dir, "xy_unfiltered.RDS"))
base::saveRDS(xy_plot,          file.path(output_dir, "xy_plot_unfiltered.RDS"))
fwrite(fov_summary,               file.path(output_dir, "fov_summary.csv"))
fwrite(section_summary,           file.path(output_dir, "section_summary.csv"))
fwrite(slide_summary,             file.path(output_dir, "slide_summary.csv"))
fwrite(shifts,                    file.path(output_dir, "slide_x_shift_for_plots.csv"))
fwrite(cells_per_fov_per_section, file.path(output_dir, "cells_per_fov_per_section.csv"))
fwrite(data.table(n_rna_targets = ncol(counts), n_negprobes = ncol(negprobes_counts), n_falsecode = ncol(falsecode_counts)),
       file.path(output_dir, "panel_sizes.csv"))
base::saveRDS(obj,              file.path(output_dir, "seurat_with_sections.RDS"))   # largest file: last
writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo.txt"))
message("All outputs saved to ", output_dir)

message("Done: ", fmt(ncol(obj)), " cells, ", fmt(sum(slide_summary$n_fov)), " FOVs, ",
        length(section_names), " tissue sections (", paste(section_names, collapse = ", "), "). No cell removed.")
