## =============================================================================
## AAA_Script1_Loading.R - data loading and pre-QC exploration
## Lives in: Cosmx_analysis/Unsupervised_clustering_latest/AAA/AAA_Script1_Loading.R
## =============================================================================
## Same code as the workbook page "Data loading and pre-QC exploration" (Steps 1-10).
## Reads the AtoMx export, checks it, finds and names the tissue sections (AAA48, AAA45, AAA38,
## AAA40, AAA46, AAA2, from SECTION_CENTRES_MM in the set-up code), summarises each section / FOV /
## slide and the transcript-count bands, draws the maps, and saves what the quality-control step
## reads. No cell is removed.
##
## Needs, in the same folder: config_AAA.yaml (paths, settings) and functions_AAA.R
## Writes to: paths: load_dir in config_AAA.yaml (Loading/)
## RUN: step by step (Cmd+Enter), or  source("AAA_Script1_Loading.R", echo = TRUE)
##      (echo = TRUE prints the tables, as on the workbook page)
## =============================================================================


## =============================================================================
## SET-UP: packages, configuration file, helper functions, output folders, section-naming rules
## =============================================================================
suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(Matrix); library(data.table)
  library(dbscan); library(ggplot2); library(yaml)
})

## folder holding config_AAA.yaml and functions_AAA.R
script_dir <- "/Users/maryamuhabilausman/Desktop/Cosmx_analysis/Unsupervised_clustering_latest/AAA"   # <- change here
cfg <- read_yaml(file.path(script_dir, "config_AAA.yaml"), fileEncoding = "UTF-8")
source(file.path(script_dir, "functions_AAA.R"))
if (!exists("%||%", mode = "function")) `%||%` <- function(a, b) if (is.null(a)) b else a

## stop at once if functions_AAA.R is an older version
need_fun <- c("resolve_export_dir", "export_files", "slide_of_cell", "slide_shifts", "get_counts", "fmt", "gsave",
              "find_sections_per_slide", "hull_area_mm2", "assign_tx_band", "tx_band_labels", "plot_tx_bands")
miss_fun <- need_fun[!vapply(need_fun, exists, logical(1), mode = "function")]
if (length(miss_fun)) stop("functions_AAA.R does not define: ", paste(miss_fun, collapse = ", "))

## output folders
output_dir <- cfg$paths$load_dir
dpi        <- cfg$plot_dpi %||% 300
dir_plots  <- file.path(output_dir, "spatial_plots")
plot_dirs  <- setNames(file.path(dir_plots, c("01_sections", "02_FOV_mean_transcripts", "03_cell_transcripts",
                                              "04_FOV_median_transcripts")),
                       c("sections", "fov_mean", "cell", "fov_median"))
for (d in c(output_dir, plot_dirs)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

## section names: A1, A2, A3 ... in reading order (rows top to bottom, left to right within a row)
SECTION_PREFIX <- cfg$sections$label_prefix %||% "A"
order_sections_reading <- function(cen, row_gap_mm = 3) {
  cen <- as.data.table(copy(cen))
  setorder(cen, slide, -y)
  cen[, row := cumsum(c(TRUE, abs(diff(y)) > row_gap_mm)), by = slide]
  setorder(cen, slide, row, x)
  cen[, reading_order := seq_len(.N), by = slide]
  cen[, col_in_row := rowid(slide, row)]
  cen[]
}
label_sections_reading <- function(ord, prefix = SECTION_PREFIX) {
  setorder(ord, slide, reading_order)
  ord[, section_id_positional := paste0(prefix, seq_len(.N))]
  ord[]
}
write_mapping_template <- function(map_dt, path) {
  lines <- c("## Paste this block into config_AAA.yaml under  sections:  and replace the",
             "## names on the right with the real sample / patient IDs.",
             "section_name_mapping:",
             sprintf("  %s: %s        # %s, n = %s cells",
                     map_dt$section_id_placeholder, map_dt$section_id_positional,
                     map_dt$position, format(map_dt$n, big.mark = ",")))
  writeLines(lines, path)
  invisible(path)
}
## sample names of the AAA sections, in the order they are shown, with the approximate centre (x, y in mm)
## of each tissue piece on the slide map. Step 6 names each section after the nearest centre.
## sections: section_centres_mm in config_AAA.yaml, if set, replaces this list.
SECTION_CENTRES_MM <- list(AAA48 = c(2.0, 10.7), AAA45 = c(2.0, 0.9), AAA38 = c(10.5, 17.3),
                           AAA40 = c(10.2, 7.8), AAA46 = c(11.2, 1.2), AAA2 = c(14.8, 13.4))
## section names in natural order: AAA2 before AAA38, A2 before A10 (text first, then the trailing number)
section_order <- function(x) {
  u <- unique(as.character(x)); u <- u[!is.na(u)]
  num <- suppressWarnings(as.numeric(sub("^.*?([0-9]+)$", "\\1", u, perl = TRUE)))
  num[!grepl("[0-9]$", u)] <- NA_real_
  u[order(sub("[0-9]+$", "", u), num, u)]
}


## =============================================================================
## STEP 1: Read the AtoMx export
## =============================================================================
cfg$paths$export_dir <- resolve_export_dir(cfg); message("AtoMx export: ", cfg$paths$export_dir)
stopifnot("export folder not found - run 00_download_AAA_AtoMx_export.sh" = dir.exists(cfg$paths$export_dir))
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
## STEP 6: Find and name the tissue sections
## =============================================================================
sc <- cfg$sections %||% list()

## 1. DBSCAN on cell positions, separately on each slide -> section1, section2 ...
obj$section_id_placeholder <- find_sections_per_slide(as.data.table(obj[[c("slide", "x_slide_mm", "y_slide_mm")]]),
                                                      sc$eps_mm, sc$min_pts)
n_sec <- uniqueN(obj$section_id_placeholder)
message("DBSCAN found ", n_sec, " tissue sections")
if (!is.null(sc$expected_n_sections) && n_sec != sc$expected_n_sections)
  warning("Expected ", sc$expected_n_sections, " sections - adjust eps_mm")

## 2. positional names A1, A2 ... in reading order
pd  <- as.data.table(obj[[c("x_plot_mm", "y_plot_mm", "section_id_placeholder", "slide")]])
cen <- pd[, .(x = mean(x_plot_mm), y = mean(y_plot_mm), n = .N), by = .(section_id_placeholder, slide)]
ord <- label_sections_reading(order_sections_reading(cen, sc$row_gap_mm %||% 3))
ord[, position := sprintf("row %d, %d from the left", row, col_in_row)]
write_mapping_template(ord, file.path(output_dir, "section_name_mapping_template.yaml"))

## 3. sample names: each section takes the name whose centre (SECTION_CENTRES_MM in the set-up code,
##    or sections: section_centres_mm in config_AAA.yaml) lies nearest to the section's own centre
mapping <- setNames(ord$section_id_positional, ord$section_id_placeholder)
ord[, `:=`(name_source = "positional", dist_to_given_centre_mm = NA_real_)]
cfg_cen <- sc$section_centres_mm %||% SECTION_CENTRES_MM
if (length(cfg_cen)) {
  ref <- data.table(name = names(cfg_cen), x = vapply(cfg_cen, function(v) as.numeric(v[[1]]), 0),
                    y = vapply(cfg_cen, function(v) as.numeric(v[[2]]), 0))
  k <- vapply(seq_len(nrow(ord)), function(i) which.min((ref$x - ord$x[i])^2 + (ref$y - ord$y[i])^2), 1L)
  ord[, `:=`(dist_to_given_centre_mm = round(sqrt((ref$x[k] - x)^2 + (ref$y[k] - y)^2), 2),
             name_source = "section_centres_mm")]
  mapping[ord$section_id_placeholder] <- ref$name[k]
  stopifnot("two sections are nearest to the same centre in section_centres_mm" = !anyDuplicated(ref$name[k]),
            "a section is more than 2 mm from every centre in section_centres_mm" = all(ord$dist_to_given_centre_mm < 2))
  if (nrow(ref) != nrow(ord)) warning(nrow(ref), " centres given, ", nrow(ord), " sections found")
}
## a name given directly for a DBSCAN cluster (sections: section_name_mapping) is used only when no centres are given
cfg_map <- unlist(sc$section_name_mapping)
if (length(cfg_map) && !length(cfg_cen)) {
  hit <- intersect(trimws(names(cfg_map)), names(mapping))
  mapping[hit] <- trimws(as.character(cfg_map[hit]))
  ord[section_id_placeholder %in% hit, name_source := "section_name_mapping"]
}
ord[, section_id_final := unname(mapping[section_id_placeholder])]
obj$section_id <- unname(mapping[obj$section_id_placeholder])
stopifnot("section_id has NA" = !anyNA(obj$section_id))
fwrite(ord, file.path(output_dir, "section_name_audit.csv"))

## display order: the order of the centres list (AAA48, AAA45, AAA38, AAA40, AAA46, AAA2), else natural order
section_names <- if (length(cfg_cen)) intersect(names(cfg_cen), obj$section_id) else character(0)
section_names <- c(section_names, setdiff(section_order(obj$section_id), section_names))
message("section names: ", paste(section_names, collapse = ", "))
ord[, .(section = section_id_final, DBSCAN_cluster = section_id_placeholder, centre_x_mm = round(x, 2), centre_y_mm = round(y, 2),
        n_cells = n, name_source, dist_to_given_centre_mm)]

## ---- map of the tissue sections
lab <- pd[, .(x = mean(x_plot_mm), y = max(y_plot_mm), n = .N), by = section_id_placeholder]
lab[, label := paste0(mapping[section_id_placeholder], " (", sub("section", "section ", section_id_placeholder), ")\n",
                      fmt(n), " cells")]
pd[, section_id := factor(mapping[section_id_placeholder], levels = section_names)]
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
                      mean_tx_per_cell = mean(nCount_RNA), median_tx_per_cell = median(nCount_RNA),
                      median_cell_area_um2 = median(Area.um2),
                      fov_x_min_mm = min(x_slide_mm), fov_x_max_mm = max(x_slide_mm),
                      fov_y_min_mm = min(y_slide_mm), fov_y_max_mm = max(y_slide_mm),
                      fov_x_centre_mm = mean(range(x_slide_mm)), fov_y_centre_mm = mean(range(y_slide_mm))),
                  by = .(slide, section_id, fov)][order(slide, match(section_id, section_names), fov)]
cells_per_fov_per_section <- dcast(fov_summary, slide + fov ~ section_id, value.var = "n_cells", fill = 0)

section_summary <- md[, .(slide = slide[1], n_fov = uniqueN(fov), n_cells = .N, total_transcripts = sum(nCount_RNA),
                          median_tx_per_cell = median(nCount_RNA), median_genes_per_cell = median(nFeature_RNA),
                          median_cell_area_um2 = median(Area.um2),
                          tissue_area_hull_mm2 = hull_area_mm2(x_slide_mm, y_slide_mm),
                          mean_negmean = mean(negmean), mean_falsecodemean = mean(falsecodemean)),
                      by = section_id][order(slide, match(section_id, section_names))]
section_summary[, cells_per_mm2 := round(n_cells / tissue_area_hull_mm2)]
slide_summary <- md[, .(n_sections = uniqueN(section_id), n_fov = uniqueN(fov), n_cells = .N,
                        total_transcripts = sum(nCount_RNA), median_tx_per_cell = median(nCount_RNA)), by = slide]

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
in_order <- function(dt) dt[order(match(section_id, c(section_names, "All sections")))]   # rows in section order
band_cells <- in_order(band_cells)
band_cells_pct <- copy(band_cells)
lv <- levels(md$band)
band_cells_pct[, (lv) := lapply(.SD, function(v) round(100 * v / rowSums(band_cells[, ..lv]), 2)), .SDcols = lv]
fov_summary[, `:=`(band_mean = assign_tx_band(mean_tx_per_cell, tx_breaks), band_median = assign_tx_band(median_tx_per_cell, tx_breaks))]
band_fov <- function(col) in_order(dcast(rbind(fov_summary[, .N, by = c("section_id", col)],
                                               fov_summary[, .(section_id = "All sections", N = .N), by = col]),
                                         as.formula(paste("section_id ~", col)), value.var = "N", fill = 0, drop = FALSE))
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
