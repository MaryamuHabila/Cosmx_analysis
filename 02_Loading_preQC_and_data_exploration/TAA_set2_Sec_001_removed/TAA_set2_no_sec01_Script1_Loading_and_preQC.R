## =============================================================================
## TAA_set2_no_sec01_Script1_Loading_and_preQC.R - loading, pre-QC checks and data exploration (S1_sec01 left out in Step 6)
## =============================================================================
## TAA set 2 (TM_AC TAA set 2) WITHOUT the tissue section S1_sec01: 5 sections, S1_sec02 to S1_sec06.
## All R code of the workbook page of the same name (.qmd), in the order of the page (taken from it).
## Uses config_TAA.yaml and functions_TAA.R of the 6-section TAA run (script_dir, only read); results go to results_root:
##   /Volumes/Untitled 2 1/Celltyping_Dec/TAA_set2_without_high_transcript
## The results of the 6-section run are never changed.
## RUN: source("TAA_set2_no_sec01_Script1_Loading_and_preQC.R", echo = TRUE)
## =============================================================================

## -----------------------------------------------------------------------------
#| label: setup
#| code-fold: true
#| code-summary: "Set-up code: packages, configuration file, helper functions, output folders (explained under Settings and files)"
#| message: false
#| warning: false
suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(Matrix); library(data.table)
  library(dbscan); library(ggplot2); library(yaml)
})

## folder holding config_TAA.yaml and functions_TAA.R (those of the 6-section TAA run; only read)
script_dir <- "/Users/maryamuhabilausman/Desktop/Cosmx_analysis/Scripts_TAA_Final_Dec_2026"   # <- change here
cfg <- read_yaml(file.path(script_dir, "config_TAA.yaml"), fileEncoding = "UTF-8")
source(file.path(script_dir, "functions_TAA.R"))
if (!exists("%||%", mode = "function")) `%||%` <- function(a, b) if (is.null(a)) b else a

## the external disk can be mounted as "Untitled 2" or as "Untitled 2 1": a path of the configuration file on a disk that
## is not mounted under that name is taken from the disk that is (the same folders and files; nothing is copied or moved)
fix_volume <- function(p) {
  if (!is.character(p) || length(p) != 1 || is.na(p) || !grepl("^/Volumes/[^/]+/", p) || file.exists(p)) return(p)
  alt <- file.path(Sys.glob("/Volumes/Untitled 2*"), sub("^/Volumes/[^/]+/", "", p))
  alt <- alt[file.exists(alt)]
  if (length(alt)) { message("on the mounted disk: ", alt[1]); alt[1] } else p
}
for (k in names(cfg$paths)) if (!is.null(cfg$paths[[k]])) cfg$paths[[k]] <- fix_volume(cfg$paths[[k]])

## THIS RUN: TAA set 2 without S1_sec01. The AtoMx export, the section settings and every other setting are those of
## config_TAA.yaml (6-section run); only the results go to a new folder, and the sections below are left out.
drop_sections <- c("S1_sec01")                                    # <- the tissue section(s) left out of this run
results_root  <- "/Volumes/Untitled 2 1/Celltyping_Dec/TAA_set2_without_high_transcript"   # <- change here
if (!dir.exists(dirname(results_root))) {                          # the disk mounted under its other name
  alt <- Sys.glob(file.path("/Volumes/Untitled 2*", "Celltyping_Dec"))
  if (length(alt)) results_root <- file.path(alt[1], basename(results_root))
}
message("results of this run: ", results_root)
src_load_dir <- cfg$paths$load_dir                                # the loading folder of the 6-section run (Loading_TAA): only read
cfg$paths$load_dir <- file.path(results_root, "Loading_TAA_set2_without_sec01")   # the results of the 6-section run are not touched
cfg$sample_label   <- paste0(cfg$sample_label %||% "TAA CosMx", ", without ", paste(drop_sections, collapse = ", "))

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

## the results folder must be writable before anything is read (an external disk can be mounted read-only, or be full);
## the reason given by the system (e.g. "Read-only file system", "No space left on device") is printed
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE, showWarnings = TRUE)
test_file <- file.path(output_dir, ".write_test")
ok_write  <- dir.exists(output_dir) &&
  isTRUE(tryCatch(file.create(test_file), warning = function(w) { message("  system: ", conditionMessage(w)); FALSE }))
if (ok_write) unlink(test_file)
if (!ok_write) stop("cannot write to ", output_dir, "\n  the disk ", sub("^(/Volumes/[^/]+).*$", "\\1", output_dir),
                    " is read-only, full or not writable. Check in the Terminal:  mount | grep Volumes   and   df -h ",
                    shQuote(sub("^(/Volumes/[^/]+).*$", "\\1", output_dir)))
message("results folder is writable: ", output_dir)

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


## -----------------------------------------------------------------------------
#| label: display-helper
#| echo: false
## Display only: copies saved PNGs next to this page so they appear in the website.
show_png <- function(files) {
  files <- files[file.exists(files)]
  if (!length(files)) return(invisible(NULL))
  dir.create("figures_preqc", showWarnings = FALSE)
  dest <- file.path("figures_preqc", basename(files))
  file.copy(files, dest, overwrite = TRUE)
  knitr::include_graphics(dest)
}


## -----------------------------------------------------------------------------
#| label: step1-read
if (!dir.exists(cfg$paths$export_dir)) {                       # export moved: look for it in <results_root>/00_AtoMx_export
  cand <- list.dirs(file.path(cfg$paths$results_root, "00_AtoMx_export"), recursive = FALSE)
  same <- cand[basename(cand) == basename(cfg$paths$export_dir)]                   # the same export folder
  has_obj <- cand[vapply(cand, function(d) length(list.files(d, "seuratObject.*\\.rds$", recursive = TRUE, ignore.case = TRUE)) > 0, logical(1))]
  if (length(same) == 1) cfg$paths$export_dir <- same else if (length(cand) == 1) cfg$paths$export_dir <- cand else
    if (length(has_obj) == 1) cfg$paths$export_dir <- has_obj
}
src_obj_file <- file.path(src_load_dir, "seurat_with_sections.RDS")             # the 6-section run's object (all cells, unfiltered)
if (dir.exists(cfg$paths$export_dir)) {
  message("AtoMx export: ", cfg$paths$export_dir)
  files <- export_files(cfg$paths$export_dir)
  print(lapply(files, basename))                               # what the export holds
  seurat_file <- cfg$paths$seurat_file %||% files$seurat[1]
  if (!is.null(seurat_file) && !is.na(seurat_file) && file.exists(seurat_file)) {
    message("reading ", seurat_file)
    obj <- readRDS(seurat_file)
  } else {
    message("no seuratObject*.RDS in the export: building the object from the flat files")
    obj <- build_seurat_from_flatfiles(files, cfg$px_um, cfg$control_probe_regex)
  }
} else {
  ## no export on the disk: the object saved by the Loading page of the 6-section run is read instead. It is the AtoMx
  ## object with ALL its cells (no cell removed), the same counts and positions; the sections are found again in Step 6.
  message("AtoMx export not found: ", cfg$paths$export_dir, "\n  (folders in 00_AtoMx_export: ",
          paste(basename(list.dirs(file.path(cfg$paths$results_root, "00_AtoMx_export"), recursive = FALSE)), collapse = ", "), ")")
  stopifnot("neither the AtoMx export nor seurat_with_sections.RDS of the 6-section run (Loading_TAA) was found - set paths: export_dir in config_TAA.yaml" =
              file.exists(src_obj_file))
  message("reading the object of the 6-section run instead: ", src_obj_file)
  obj   <- readRDS(src_obj_file)
  files <- list(seurat = src_obj_file, fovpos = character(0))  # no flat files: the FOV-position file of Step 5 is not shown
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


## -----------------------------------------------------------------------------
#| label: step1-inspect
obj
SeuratObject::Assays(obj)
SeuratObject::Images(obj)
head(SeuratObject::Cells(obj))
colnames(obj[[]])


## -----------------------------------------------------------------------------
#| label: step2-validate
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


## -----------------------------------------------------------------------------
#| label: step3-slides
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


## -----------------------------------------------------------------------------
#| label: step4-counts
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


## -----------------------------------------------------------------------------
#| label: step5-positions
img_names <- SeuratObject::Images(obj); print(img_names)                     # one image per slide
centroids_df <- rbindlist(lapply(img_names, function(im)
  as.data.table(SeuratObject::GetTissueCoordinates(obj[[im]], which = "centroids"))[, image := im]), fill = TRUE)
cen_ok <- isTRUE(all.equal(centroids_df$x, xy[centroids_df$cell, "x_mm"], check.attributes = FALSE)) &&
  isTRUE(all.equal(centroids_df$y, xy[centroids_df$cell, "y_mm"], check.attributes = FALSE))
message("centroids = x_slide_mm / y_slide_mm: ", cen_ok)

fov_positions_flat <- if (length(files$fovpos)) rbindlist(lapply(files$fovpos, function(f) fread(f)[, file := basename(f)]), fill = TRUE) else NULL
if (!is.null(fov_positions_flat)) head(fov_positions_flat)


## -----------------------------------------------------------------------------
#| label: step6-sections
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

## 5. the sections left out of this run (drop_sections): their cells are removed after the maps below (Step 6, last part).
##    The record of the sections (_sections_signature.txt) and the section names already describe the cells that are kept.
stopifnot("drop_sections names a section that was not found" = all(drop_sections %in% obj$section_id))
keep_sec <- !obj$section_id %in% drop_sections
## 6. results made with other tissue sections are moved aside, then the folders are made
archive_if_sections_changed(output_dir, sections_signature(SeuratObject::Cells(obj)[keep_sec], obj$section_id[keep_sec]),
                            n_sec - length(drop_sections))
for (d in c(output_dir, plot_dirs)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
write_mapping_template(ord, file.path(output_dir, "section_name_mapping_template.yaml"))
fwrite(ord, file.path(output_dir, "section_name_audit.csv"))

section_names <- section_order(obj$section_id[keep_sec])                 # the sections of this run
ord[, in_this_run := !section_id %in% drop_sections]
ord[, .(section = section_id, DBSCAN_group = dbscan_group, position, n_cells = n, name_source, in_this_run)]


## -----------------------------------------------------------------------------
#| label: step6-plot
#| code-fold: true
#| code-summary: "Code for the map"
#| fig-width: 9
#| fig-height: 10
lab <- pd[, .(x = mean(x_plot_mm), y = max(y_plot_mm), n = .N), by = .(section_positional, dbscan_group)]
lab[, label := paste0(mapping[section_positional], " (", sub("_piece", ", piece ", sub("section", "section ", dbscan_group)), ")\n",
                      fmt(n), " cells", ifelse(mapping[section_positional] %in% drop_sections, "\nLEFT OUT of this run", ""))]
pd[, section_id := factor(mapping[section_positional], levels = section_names)]
p_sections <- ggplot(pd, aes(x_plot_mm, y_plot_mm, colour = section_id)) +
  geom_point(size = 0.05, alpha = 0.4) +
  geom_label(data = lab, aes(x, y, label = label), inherit.aes = FALSE,
             size = 3, vjust = -0.15, lineheight = 0.9, fontface = "bold") +
  scale_x_continuous(expand = expansion(mult = 0.15)) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.12))) +
  coord_fixed(clip = "off") + theme_minimal() + theme(legend.position = "none") +
  labs(title = paste0(length(section_names) + length(drop_sections), " tissue sections found; ", length(section_names), " in this run (grey: left out)"),
       subtitle = cfg$sample_label,
       x = "x (mm)", y = "y (mm)")
gsave(p_sections, file.path(plot_dirs[["sections"]], "section_overview_plot.png"), 9, 10, dpi)
p_sections


## -----------------------------------------------------------------------------
#| label: step6-split
#| code-fold: true
#| code-summary: "Code for the close-up"
#| fig-width: 8
#| fig-height: 6
for (nm in names(split_cells)) {
  i <- split_cells[[nm]]
  d <- data.table(x = obj$x_slide_mm[i], y = obj$y_slide_mm[i], section_id = obj$section_id[i])
  n <- d[, .N, by = section_id][order(section_id)]
  p_split <- ggplot(d, aes(x, y, colour = section_id)) + geom_point(size = 0.15, shape = 16) +
    scale_colour_discrete(breaks = n$section_id, labels = paste0(n$section_id, " (n = ", fmt(n$N), ")")) +
    guides(colour = guide_legend(override.aes = list(size = 4))) + coord_fixed() + theme_bw() +
    labs(title = paste0("DBSCAN group ", nm, ", split into ", paste(n$section_id, collapse = " and ")),
         x = "x (mm)", y = "y (mm)", colour = NULL)
  gsave(p_split, file.path(plot_dirs[["sections"]], paste0("split_check_", paste(n$section_id, collapse = "_"), ".png")), 8, 6, dpi)
  print(p_split)
}


## -----------------------------------------------------------------------------
#| label: step6-drop
## the cells of the sections left out (drop_sections) are removed from the object, the count matrices and the positions;
## every later step and every saved file holds only the sections of this run
dropped <- data.table(section_id = obj$section_id, kept = keep_sec)[, .(cells = .N), by = .(section_id, in_this_run = kept)]
obj              <- subset(obj, cells = SeuratObject::Cells(obj)[keep_sec])
counts           <- counts[keep_sec, , drop = FALSE]
negprobes_counts <- negprobes_counts[keep_sec, , drop = FALSE]
falsecode_counts <- falsecode_counts[keep_sec, , drop = FALSE]
xy               <- xy[keep_sec, , drop = FALSE]
xy_plot          <- xy_plot[keep_sec, , drop = FALSE]
stopifnot(identical(rownames(counts), SeuratObject::Cells(obj)), identical(rownames(xy), SeuratObject::Cells(obj)),
          identical(unname(obj$cell_id), SeuratObject::Cells(obj)), !any(obj$section_id %in% drop_sections),
          all(rowSums(counts) == obj$nCount_RNA))
fwrite(dropped, file.path(output_dir, "sections_kept_and_left_out.csv"))
message(fmt(sum(dropped[in_this_run == FALSE, cells])), " cells of ", paste(drop_sections, collapse = ", "), " left out; ",
        fmt(ncol(obj)), " cells in ", length(section_names), " sections kept")
dropped[order(match(section_id, section_order(section_id)))]


## -----------------------------------------------------------------------------
#| label: step7-summaries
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


## -----------------------------------------------------------------------------
#| label: step7-section-table
section_summary[match(section_names, section_id)]


## -----------------------------------------------------------------------------
#| label: step7-slide-table
slide_summary


## -----------------------------------------------------------------------------
#| label: step7-fov-table
head(fov_summary[, .(slide, section_id, fov, n_cells, total_transcripts, mean_tx_per_cell,
                     median_tx_per_cell, median_cell_area_um2)], 10)


## -----------------------------------------------------------------------------
#| label: step8-bands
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


## -----------------------------------------------------------------------------
#| label: step8-cells
band_cells


## -----------------------------------------------------------------------------
#| label: step8-cells-pct
band_cells_pct


## -----------------------------------------------------------------------------
#| label: step8-fov-mean
band_fov_mean


## -----------------------------------------------------------------------------
#| label: step8-fov-median
band_fov_median


## -----------------------------------------------------------------------------
#| label: step9-fovs
#| code-fold: true
#| code-summary: "Code for these maps"
md[, section_id := factor(section_id, levels = section_names)]
for (sec in section_names) {
  d <- md[section_id == sec]; fl <- fov_summary[section_id == sec]
  p <- ggplot(d, aes(x_slide_mm, y_slide_mm, colour = factor(fov))) + geom_point(size = 0.1, alpha = 0.5, show.legend = FALSE) +
    geom_text(data = fl, aes(fov_x_centre_mm, fov_y_centre_mm, label = fov), colour = "black", size = 2.5) +
    coord_fixed() + theme_minimal() + labs(title = paste0(sec, " - ", fmt(nrow(d)), " cells, ", nrow(fl), " FOVs"), x = "x (mm)", y = "y (mm)")
  gsave(p, file.path(plot_dirs[["sections"]], paste0(sec, "_spatial_by_fov.png")), 7, 7, dpi)
}


## -----------------------------------------------------------------------------
#| label: step9-fovs-show
#| echo: false
#| layout-ncol: 2
show_png(file.path(plot_dirs[["sections"]], paste0(section_names, "_spatial_by_fov.png")))


## -----------------------------------------------------------------------------
#| label: step9-bands
#| code-fold: true
#| code-summary: "Code for these maps"
for (sec in section_names) {
  plot_tx_bands(md, fov_summary, sec, "fov", "mean", tx_breaks, tx_colours, dpi,
                file.path(plot_dirs[["fov_mean"]], paste0(sec, "_FOV_mean_transcripts.png")))
  plot_tx_bands(md, fov_summary, sec, "cell", breaks = tx_breaks, colours = tx_colours, dpi = dpi,
                output_file = file.path(plot_dirs[["cell"]], paste0(sec, "_cell_transcripts.png")))
  plot_tx_bands(md, fov_summary, sec, "fov", "median", tx_breaks, tx_colours, dpi,
                file.path(plot_dirs[["fov_median"]], paste0(sec, "_FOV_median_transcripts.png")))
}


## -----------------------------------------------------------------------------
#| label: step9-bands-mean
#| echo: false
#| layout-ncol: 2
show_png(file.path(plot_dirs[["fov_mean"]], paste0(section_names, "_FOV_mean_transcripts.png")))


## -----------------------------------------------------------------------------
#| label: step9-bands-cell
#| echo: false
#| layout-ncol: 2
show_png(file.path(plot_dirs[["cell"]], paste0(section_names, "_cell_transcripts.png")))


## -----------------------------------------------------------------------------
#| label: step9-bands-median
#| echo: false
#| layout-ncol: 2
show_png(file.path(plot_dirs[["fov_median"]], paste0(section_names, "_FOV_median_transcripts.png")))


## -----------------------------------------------------------------------------
#| label: step9-study
#| code-fold: true
#| code-summary: "Code for these maps"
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


## -----------------------------------------------------------------------------
#| label: step9-study-mean
#| echo: false
show_png(file.path(plot_dirs[["fov_mean"]], "00_all_sections_02_FOV_mean_transcripts.png"))


## -----------------------------------------------------------------------------
#| label: step9-study-cell
#| echo: false
show_png(file.path(plot_dirs[["cell"]], "00_all_sections_03_cell_transcripts.png"))


## -----------------------------------------------------------------------------
#| label: step9-study-median
#| echo: false
show_png(file.path(plot_dirs[["fov_median"]], "00_all_sections_04_FOV_median_transcripts.png"))


## -----------------------------------------------------------------------------
#| label: step10-save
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


## -----------------------------------------------------------------------------
#| label: summary
#| echo: false
#| results: asis
cat(sprintf("Without %s (%s cells left out), this run holds **%s cells** in **%s FOVs** on **%s slide(s)**, in **%d tissue sections** (%s). Every cell of these sections is still present: quality control starts on the next page.",
            paste(drop_sections, collapse = ", "), fmt(sum(dropped[in_this_run == FALSE, cells])),
            fmt(ncol(obj)), fmt(sum(slide_summary$n_fov)), nrow(slide_summary), length(section_names),
            paste(section_names, collapse = ", ")))


## -----------------------------------------------------------------------------
#| label: settings-read
str(cfg[c("sample_label", "paths", "px_um", "required_assays", "required_metadata",
          "expected_n_fov", "expected_n_cells", "slide_gap_mm", "sections", "transcript_bands")])


## -----------------------------------------------------------------------------
#| eval: false
#| code-fold: true
#| code-summary: "Code of these functions, as in functions_TAA.R"
## `%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a
## fmt <- function(n) format(n, big.mark = ",", scientific = FALSE, trim = TRUE)
## grid_dims <- function(n) c(min(2, n), ceiling(n / min(2, n)))         # 2 rows x as many columns as needed
## gsave <- function(p, file, width, height, dpi = 300) {
##   dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
##   ggsave(file, p, width = width, height = height, dpi = dpi, bg = "white", limitsize = FALSE)
##   invisible(file)
## }
## find_file <- function(dir, pattern, required = TRUE, what = pattern) {
##   hit <- list.files(dir, pattern = pattern, recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
##   if (!length(hit) && required) stop("no file matching '", what, "' in ", dir)
##   hit
## }
## get_counts <- function(o, assay) {
##   x <- tryCatch(SeuratObject::LayerData(o, assay = assay, layer = "counts"), error = function(e) NULL)
##   if (is.null(x)) x <- tryCatch(SeuratObject::GetAssayData(o, assay = assay, slot = "counts"), error = function(e) NULL)
##   if (is.null(x)) x <- tryCatch(o@assays[[assay]]@counts, error = function(e) NULL)
##   if (is.null(x)) stop("no counts for assay ", assay)
##   as(x, "CsparseMatrix")
## }
## export_files <- function(export_dir) {
##   f <- function(p) find_file(export_dir, p, required = FALSE)
##   list(seurat   = f("seuratObject.*\\.rds$"),
##        tx       = f("_tx_file\\.csv(\\.gz)?$"),
##        meta     = f("_metadata_file\\.csv(\\.gz)?$"),
##        expr     = f("_exprMat_file\\.csv(\\.gz)?$"),
##        fovpos   = f("_fov_positions_file\\.csv(\\.gz)?$"),
##        polygons = f("polygons\\.csv(\\.gz)?$"))
## }
## slide_of_cell <- function(cell_id) {
##   p <- tstrsplit(cell_id, "_", fixed = TRUE)
##   if (length(p) >= 4 && all(p[[1]] == "c")) return(paste0("S", p[[2]]))
##   rep("S1", length(cell_id))
## }
## slide_shifts <- function(md, gap_mm = 2) {
##   r <- as.data.table(md)[, .(xmin = min(x_slide_mm), xmax = max(x_slide_mm)), by = slide][order(slide)]
##   r[, dx := 0]
##   if (nrow(r) > 1) for (k in 2:nrow(r)) r$dx[k] <- (r$xmax[k - 1] + r$dx[k - 1]) + gap_mm - r$xmin[k]
##   r[, .(slide, dx)]
## }
## find_sections_per_slide <- function(md, eps_mm, min_pts) {
##   out <- character(nrow(md)); slides <- sort(unique(md$slide))
##   for (s in slides) {
##     i <- which(md$slide == s)
##     cl <- dbscan::dbscan(cbind(md$x_slide_mm[i], md$y_slide_mm[i]), eps = eps_mm, minPts = min_pts)$cluster
##     out[i] <- paste0(if (length(slides) > 1) paste0(s, "_") else "", "section", cl)
##   }
##   out
## }
## split_section <- function(x, y, n_parts = 2, method = "gap", eps_max = 1, eps_min = 0.3,
##                           step = 0.02, min_part_frac = 0.05, line = NULL) {
##   n <- length(x); pts <- cbind(x, y)
##   if (method == "line") {
##     stopifnot("method line: give line = [x1, y1, x2, y2] (slide mm)" = length(line) == 4, n_parts == 2)
##     side <- (line[3] - line[1]) * (y - line[2]) - (line[4] - line[2]) * (x - line[1]) > 0
##     part <- ifelse(side, 1L, 2L); eps_split <- NA_real_
##   } else if (method == "gap") {
##     min_cells <- ceiling(min_part_frac * n); eps_split <- NA_real_
##     for (e in rev(seq(eps_min, eps_max - step / 2, by = step))) {           # eps just below eps_max, going down
##       cl <- dbscan::dbscan(pts, eps = e, minPts = 1)$cluster
##       sz <- sort(table(cl), decreasing = TRUE)
##       if (length(sz) >= n_parts && sz[[n_parts]] >= min_cells) { eps_split <- e; break }
##     }
##     if (is.na(eps_split)) stop("split_section: no eps in [", eps_min, ", ", eps_max, "] mm separates ", n_parts,
##                                " pieces of >= ", min_cells, " cells - use method: line in config_TAA.yaml")
##     seeds <- as.integer(names(sz)[seq_len(n_parts)])
##     part <- match(cl, seeds)                                                 # NA = fragment not in a piece yet
##     for (e in seq(eps_split + step, eps_max + 1e-9, by = step)) {             # grow the pieces
##       if (!anyNA(part)) break
##       cl2 <- dbscan::dbscan(pts, eps = e, minPts = 1)$cluster
##       s <- data.table(cl2 = cl2, part = part)[!is.na(part), .(n_seed = uniqueN(part), seed = part[1]), by = cl2][n_seed == 1]
##       i <- is.na(part) & cl2 %in% s$cl2
##       part[i] <- s$seed[match(cl2[i], s$cl2)]
##     }
##     if (anyNA(part)) {
##       j <- which(!is.na(part)); k <- which(is.na(part))
##       part[k] <- part[j][dbscan::kNN(pts[j, , drop = FALSE], k = 1, query = pts[k, , drop = FALSE])$id[, 1]]
##     }
##   } else stop("split_section: method must be 'gap' or 'line'")
##   mx <- tapply(x, part, mean)                                                # number parts left to right
##   part <- match(part, as.integer(names(mx)[order(mx)]))
##   list(part = part, eps_split = eps_split)
## }
## sections_signature <- function(cell_id, section_id) {
##   f <- tempfile(); on.exit(unlink(f))
##   writeLines(paste(cell_id, section_id, sep = "\t"), f)
##   unname(tools::md5sum(f))
## }
## archive_if_sections_changed <- function(dir, sig, n_sections) {
##   sig_file <- file.path(dir, "_sections_signature.txt")
##   old <- if (file.exists(sig_file)) readLines(sig_file) else character(0)
##   has_results <- dir.exists(dir) && length(setdiff(list.files(dir), "_sections_signature.txt")) > 0
##   moved_to <- NULL
##   if (has_results && !identical(old[1], sig)) {
##     old_n <- if (length(old) >= 2) sub(" .*", "", old[2]) else "previous"
##     moved_to <- paste0(dir, "_archive_", old_n, "_sections_", format(Sys.time(), "%Y%m%d_%H%M%S"))
##     if (!file.rename(dir, moved_to)) stop("could not move the old results ", dir, " to ", moved_to)
##     message("Results made with other tissue sections moved (kept, not deleted):\n  ", dir, "\n  -> ", moved_to)
##   }
##   dir.create(dir, recursive = TRUE, showWarnings = FALSE)
##   writeLines(c(sig, paste(n_sections, "sections"), format(Sys.time())), sig_file)
##   invisible(moved_to)
## }
## hull_area_mm2 <- function(x, y) {
##   if (length(x) < 3) return(0)
##   h <- chull(x, y); xs <- x[h]; ys <- y[h]
##   abs(sum(xs * c(ys[-1], ys[1]) - c(xs[-1], xs[1]) * ys)) / 2
## }
## tx_band_labels <- function(breaks) {
##   b <- breaks; n <- length(b)
##   mid <- if (n > 2) paste0(b[1:(n - 2)], " to <", b[2:(n - 1)]) else character(0)
##   c(paste0("0 to <", b[1]), mid, paste0(b[n - 1], " to ", b[n]), paste0(">", b[n]))
## }
## assign_tx_band <- function(x, breaks) {
##   labs <- tx_band_labels(breaks); nb <- length(breaks)
##   k <- findInterval(x, breaks[-nb]) + 1                                # bands below the last break
##   k[x > breaks[nb]] <- nb + 1                                          # > last break (last break itself stays in band nb)
##   factor(labs[k], levels = labs)
## }
## plot_tx_bands <- function(md, fov_summary, sec, level = c("fov", "cell"), statistic = "mean",
##                           breaks, colours, dpi = 300, output_file) {
##   level <- match.arg(level)
##   d <- copy(md[section_id == sec]); if ("band" %in% names(d)) d[, band := NULL]
##   labs <- tx_band_labels(breaks); cols <- setNames(colours, labs)
##   if (level == "fov") {
##     fs <- fov_summary[section_id == sec]
##     v  <- fs[[paste0(statistic, "_tx_per_cell")]]
##     d  <- merge(d, data.table(fov = fs$fov, band = assign_tx_band(v, breaks)), by = "fov")
##     lab <- fs[, .(x = fov_x_centre_mm, y = fov_y_centre_mm, label = paste0(fov, "\n", round(v)))]
##     ttl <- paste0(sec, ": FOV ", statistic, " transcripts per cell (all cells of an FOV share its colour)")
##     n_tab <- table(assign_tx_band(v, breaks)); unit <- "FOVs"
##   } else {
##     d[, band := assign_tx_band(nCount_RNA, breaks)]
##     lab <- NULL
##     ttl <- paste0(sec, ": transcripts in each cell (own nCount_RNA)")
##     n_tab <- table(d$band); unit <- "cells"
##   }
##   leg <- paste0(labs, "  (n = ", fmt(as.integer(n_tab[labs])), " ", unit, ")")
##   p <- ggplot(d, aes(x_slide_mm, y_slide_mm, colour = band)) +
##     geom_point(size = 0.25, shape = 16) +
##     scale_colour_manual(values = cols, breaks = labs, labels = leg, drop = FALSE, name = "Transcripts\nper cell") +
##     guides(colour = guide_legend(override.aes = list(size = 4))) + coord_fixed() + theme_minimal() +
##     labs(title = ttl, subtitle = paste0(fmt(nrow(d)), " cells, median ", median(d$nCount_RNA), " transcripts per cell"),
##          x = "x (mm)", y = "y (mm)")
##   if (!is.null(lab)) p <- p + geom_text(data = lab, aes(x, y, label = label), inherit.aes = FALSE, size = 1.8, lineheight = 0.8)
##   gsave(p, output_file, 9, 8, dpi)
## }
## ## build_seurat_from_flatfiles() is also in functions_TAA.R; it is used only when an export has no Seurat object.

