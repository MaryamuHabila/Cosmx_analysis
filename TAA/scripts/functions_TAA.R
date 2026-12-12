## =============================================================================
## functions_TAA.R - helper functions of the TAA scripts
## Lives in: Cosmx_analysis/Scripts_TAA_Final_Dec_2026/functions_TAA.R
## =============================================================================
## Same functions and plots as functions_Control.R / functions_QC_COUNTS_AAA.R, made
## SLIDE-AWARE: the TAA study (251,000 cells) may hold more than one slide, and FOV
## numbers and slide coordinates repeat between slides. So:
##   sections      DBSCAN within each slide
##   QC 05         FOV QC within each section (FOV numbers unique there)
##   QC 08         SBR smoothing within each slide
##   QC 09         transcripts linked to cells within each slide
##   plots         slides placed side by side (x_plot_mm = x_slide_mm + slide shift)
## With one slide every result is the same as the Control / AAA code.
## 6-SECTION UPDATE: split_section() splits a DBSCAN section holding two tissue pieces;
## sections_signature() / archive_if_sections_changed() move results made with other
## sections aside (renamed <folder>_archive_..., never deleted) before they are remade.
## =============================================================================

suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a

## =============================================================================
## general
## =============================================================================
fmt <- function(n) format(n, big.mark = ",", scientific = FALSE, trim = TRUE)
grid_dims <- function(n) c(min(2, n), ceiling(n / min(2, n)))         # 2 rows x as many columns as needed
png_name <- function(file) gsub("%", "%%", file, fixed = TRUE)        # "%" in folder names (png() code)
save_png <- function(draw_fun, file, width, height, res = 300) {
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  png(png_name(file), width = width, height = height, units = "in", res = res)
  on.exit(dev.off())
  draw_fun()
  invisible(file)
}
slide_wh <- function(pts, extra_h = 0.8) {                             # PNG size with the slide's shape
  rx <- diff(range(pts[, 1])); ry <- diff(range(pts[, 2]))
  c(10 * rx / max(rx, ry) + 0.5, 10 * ry / max(rx, ry) + extra_h)
}
gsave <- function(p, file, width, height, dpi = 300) {
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  ggsave(file, p, width = width, height = height, dpi = dpi, bg = "white", limitsize = FALSE)
  invisible(file)
}
find_file <- function(dir, pattern, required = TRUE, what = pattern) {
  hit <- list.files(dir, pattern = pattern, recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
  if (!length(hit) && required) stop("no file matching '", what, "' in ", dir)
  hit
}

## counts of one assay (Seurat v5 layer, v4 slot, or old v3 assay slot)
get_counts <- function(o, assay) {
  x <- tryCatch(SeuratObject::LayerData(o, assay = assay, layer = "counts"), error = function(e) NULL)
  if (is.null(x)) x <- tryCatch(SeuratObject::GetAssayData(o, assay = assay, slot = "counts"), error = function(e) NULL)
  if (is.null(x)) x <- tryCatch(o@assays[[assay]]@counts, error = function(e) NULL)
  if (is.null(x)) stop("no counts for assay ", assay)
  as(x, "CsparseMatrix")
}
same_counts <- function(A, B) identical(dim(A), dim(B)) && identical(dimnames(A), dimnames(B)) && max(abs(A - B)) == 0


## =============================================================================
## Loading: export files, slides, sections, areas, transcript bands
## =============================================================================
## AtoMx export: Seurat object + flat files (one set per slide)
export_files <- function(export_dir) {
  f <- function(p) find_file(export_dir, p, required = FALSE)
  list(seurat   = f("seuratObject.*\\.rds$"),
       tx       = f("_tx_file\\.csv(\\.gz)?$"),
       meta     = f("_metadata_file\\.csv(\\.gz)?$"),
       expr     = f("_exprMat_file\\.csv(\\.gz)?$"),
       fovpos   = f("_fov_positions_file\\.csv(\\.gz)?$"),
       polygons = f("polygons\\.csv(\\.gz)?$"))
}

## slide of every cell = number in "c_<slide>_<fov>_<cell>" (always present in AtoMx cell names)
slide_of_cell <- function(cell_id) {
  p <- tstrsplit(cell_id, "_", fixed = TRUE)
  if (length(p) >= 4 && all(p[[1]] == "c")) return(paste0("S", p[[2]]))
  rep("S1", length(cell_id))
}

## x shift of every slide so slides sit side by side in whole-study plots
slide_shifts <- function(md, gap_mm = 2) {
  r <- as.data.table(md)[, .(xmin = min(x_slide_mm), xmax = max(x_slide_mm)), by = slide][order(slide)]
  r[, dx := 0]
  if (nrow(r) > 1) for (k in 2:nrow(r)) r$dx[k] <- (r$xmax[k - 1] + r$dx[k - 1]) + gap_mm - r$xmin[k]
  r[, .(slide, dx)]
}

## DBSCAN sections within each slide; placeholder names section<k> (one slide) or S<n>_section<k>
find_sections_per_slide <- function(md, eps_mm, min_pts) {
  out <- character(nrow(md)); slides <- sort(unique(md$slide))
  for (s in slides) {
    i <- which(md$slide == s)
    cl <- dbscan::dbscan(cbind(md$x_slide_mm[i], md$y_slide_mm[i]), eps = eps_mm, minPts = min_pts)$cluster
    out[i] <- paste0(if (length(slides) > 1) paste0(s, "_") else "", "section", cl)
  }
  out
}

## -----------------------------------------------------------------------------
## SPLIT one DBSCAN section that holds more than one tissue piece (TAA: S1_sec04 of the
## 5-section run held two pieces lying < 1 mm apart, so DBSCAN eps 1 mm joined them)
## -----------------------------------------------------------------------------
## method "gap" (automatic): the same DBSCAN (minPts 1) is run on the section's cells
##   with eps lowered from eps_max in steps of `step`; the first eps at which the
##   n_parts largest clusters each hold >= min_part_frac of the section's cells gives
##   the pieces (= the widest gap between them). The cells not in those clusters
##   (small fragments) are then given to a piece by raising eps again step by step:
##   a fragment joins the piece it connects to first (seeded single linkage), so a
##   fragment goes with the tissue it is chained to, not just the nearest one.
##   Anything left (joins both pieces at the same step) goes to the nearest piece cell.
## method "line": cells on either side of the line (x1, y1) -> (x2, y2), slide mm.
## Parts are numbered left to right (mean x), so part 1 = the left piece.
split_section <- function(x, y, n_parts = 2, method = "gap", eps_max = 1, eps_min = 0.3,
                          step = 0.02, min_part_frac = 0.05, line = NULL) {
  n <- length(x); pts <- cbind(x, y)
  if (method == "line") {
    stopifnot("method line: give line = [x1, y1, x2, y2] (slide mm)" = length(line) == 4, n_parts == 2)
    side <- (line[3] - line[1]) * (y - line[2]) - (line[4] - line[2]) * (x - line[1]) > 0
    part <- ifelse(side, 1L, 2L); eps_split <- NA_real_
  } else if (method == "gap") {
    min_cells <- ceiling(min_part_frac * n); eps_split <- NA_real_
    for (e in rev(seq(eps_min, eps_max - step / 2, by = step))) {           # eps just below eps_max, going down
      cl <- dbscan::dbscan(pts, eps = e, minPts = 1)$cluster
      sz <- sort(table(cl), decreasing = TRUE)
      if (length(sz) >= n_parts && sz[[n_parts]] >= min_cells) { eps_split <- e; break }
    }
    if (is.na(eps_split)) stop("split_section: no eps in [", eps_min, ", ", eps_max, "] mm separates ", n_parts,
                               " pieces of >= ", min_cells, " cells - use method: line in config_TAA.yaml")
    seeds <- as.integer(names(sz)[seq_len(n_parts)])
    part <- match(cl, seeds)                                                 # NA = fragment not in a piece yet
    for (e in seq(eps_split + step, eps_max + 1e-9, by = step)) {             # grow the pieces
      if (!anyNA(part)) break
      cl2 <- dbscan::dbscan(pts, eps = e, minPts = 1)$cluster
      s <- data.table(cl2 = cl2, part = part)[!is.na(part), .(n_seed = uniqueN(part), seed = part[1]), by = cl2][n_seed == 1]
      i <- is.na(part) & cl2 %in% s$cl2
      part[i] <- s$seed[match(cl2[i], s$cl2)]
    }
    if (anyNA(part)) {
      j <- which(!is.na(part)); k <- which(is.na(part))
      part[k] <- part[j][dbscan::kNN(pts[j, , drop = FALSE], k = 1, query = pts[k, , drop = FALSE])$id[, 1]]
    }
  } else stop("split_section: method must be 'gap' or 'line'")
  mx <- tapply(x, part, mean)                                                # number parts left to right
  part <- match(part, as.integer(names(mx)[order(mx)]))
  list(part = part, eps_split = eps_split)
}

## -----------------------------------------------------------------------------
## results made with OTHER sections (e.g. the 5-section run) are moved aside, not overwritten
## -----------------------------------------------------------------------------
## signature = md5 of every "cell_id <tab> section_id"; written to <dir>/_sections_signature.txt
sections_signature <- function(cell_id, section_id) {
  f <- tempfile(); on.exit(unlink(f))
  writeLines(paste(cell_id, section_id, sep = "\t"), f)
  unname(tools::md5sum(f))
}
## dir holds results of different sections (or of a run before signatures existed):
## rename it to <dir>_archive_<n>_sections_<time> (nothing deleted), then start it afresh.
## Same sections: nothing moved (finished steps are reused / skipped as before).
archive_if_sections_changed <- function(dir, sig, n_sections) {
  sig_file <- file.path(dir, "_sections_signature.txt")
  old <- if (file.exists(sig_file)) readLines(sig_file) else character(0)
  has_results <- dir.exists(dir) && length(setdiff(list.files(dir), "_sections_signature.txt")) > 0
  moved_to <- NULL
  if (has_results && !identical(old[1], sig)) {
    old_n <- if (length(old) >= 2) sub(" .*", "", old[2]) else "previous"
    moved_to <- paste0(dir, "_archive_", old_n, "_sections_", format(Sys.time(), "%Y%m%d_%H%M%S"))
    if (!file.rename(dir, moved_to)) stop("could not move the old results ", dir, " to ", moved_to)
    message("Results made with other tissue sections moved (kept, not deleted):\n  ", dir, "\n  -> ", moved_to)
  }
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(c(sig, paste(n_sections, "sections"), format(Sys.time())), sig_file)
  invisible(moved_to)
}
## stop if dir was made with other sections (a script that reads results it did not write)
check_sections_signature <- function(dir, sig, what) {
  sig_file <- file.path(dir, "_sections_signature.txt")
  if (!file.exists(sig_file) || !identical(readLines(sig_file)[1], sig))
    stop(dir, " was not made with the current tissue sections - run ", what, " first")
}
## newest <dir>_archive_* folder (NULL if none)
latest_archive <- function(dir) {
  a <- list.files(dirname(dir), pattern = paste0("^", basename(dir), "_archive_"), full.names = TRUE)
  a <- a[dir.exists(a)]
  if (length(a)) a[which.max(file.mtime(a))] else NULL
}

## occupied area: 50 µm grid squares holding >= 1 cell centre (follows ring-shaped walls)
occupied_area_mm2 <- function(x, y, bin_mm = 0.05) {
  nrow(unique(data.table(floor(x / bin_mm), floor(y / bin_mm)))) * bin_mm^2
}
## convex hull area (shoelace); includes the lumen of a ring
hull_area_mm2 <- function(x, y) {
  if (length(x) < 3) return(0)
  h <- chull(x, y); xs <- x[h]; ys <- y[h]
  abs(sum(xs * c(ys[-1], ys[1]) - c(xs[-1], xs[1]) * ys)) / 2
}

## 4 Control bands: 0 to <50 | 50 to <100 | 100 to 200 | >200 (200 in the third band)
tx_band_labels <- function(breaks) {
  b <- breaks; n <- length(b)
  mid <- if (n > 2) paste0(b[1:(n - 2)], " to <", b[2:(n - 1)]) else character(0)
  c(paste0("0 to <", b[1]), mid, paste0(b[n - 1], " to ", b[n]), paste0(">", b[n]))
}
assign_tx_band <- function(x, breaks) {
  labs <- tx_band_labels(breaks); nb <- length(breaks)
  k <- findInterval(x, breaks[-nb]) + 1                                # bands below the last break
  k[x > breaks[nb]] <- nb + 1                                          # > last break (last break itself stays in band nb)
  factor(labs[k], levels = labs)
}

## one section: cells coloured by FOV mean / FOV median / own count (Control plot A / B / extra)
plot_tx_bands <- function(md, fov_summary, sec, level = c("fov", "cell"), statistic = "mean",
                          breaks, colours, dpi = 300, output_file) {
  level <- match.arg(level)
  d <- copy(md[section_id == sec]); if ("band" %in% names(d)) d[, band := NULL]
  labs <- tx_band_labels(breaks); cols <- setNames(colours, labs)
  if (level == "fov") {
    fs <- fov_summary[section_id == sec]
    v  <- fs[[paste0(statistic, "_tx_per_cell")]]
    d  <- merge(d, data.table(fov = fs$fov, band = assign_tx_band(v, breaks)), by = "fov")
    lab <- fs[, .(x = fov_x_centre_mm, y = fov_y_centre_mm, label = paste0(fov, "\n", round(v)))]
    ttl <- paste0(sec, ": FOV ", statistic, " transcripts per cell (all cells of an FOV share its colour)")
    n_tab <- table(assign_tx_band(v, breaks)); unit <- "FOVs"
  } else {
    d[, band := assign_tx_band(nCount_RNA, breaks)]
    lab <- NULL
    ttl <- paste0(sec, ": transcripts in each cell (own nCount_RNA)")
    n_tab <- table(d$band); unit <- "cells"
  }
  leg <- paste0(labs, "  (n = ", fmt(as.integer(n_tab[labs])), " ", unit, ")")
  p <- ggplot(d, aes(x_slide_mm, y_slide_mm, colour = band)) +
    geom_point(size = 0.25, shape = 16) +
    scale_colour_manual(values = cols, breaks = labs, labels = leg, drop = FALSE, name = "Transcripts\nper cell") +
    guides(colour = guide_legend(override.aes = list(size = 4))) + coord_fixed() + theme_minimal() +
    labs(title = ttl, subtitle = paste0(fmt(nrow(d)), " cells, median ", median(d$nCount_RNA), " transcripts per cell"),
         x = "x (mm)", y = "y (mm)")
  if (!is.null(lab)) p <- p + geom_text(data = lab, aes(x, y, label = label), inherit.aes = FALSE, size = 1.8, lineheight = 0.8)
  gsave(p, output_file, 9, 8, dpi)
}

## Control 11a-2: sections labelled with their name AND their DBSCAN placeholder
plot_section_labels <- function(d, title, output_file, dpi = 300) {
  cen <- d[, .(x = mean(x_plot_mm), y = mean(y_plot_mm), n = .N), by = .(section_id, section_id_placeholder)]
  p <- ggplot(d, aes(x_plot_mm, y_plot_mm, colour = section_id)) + geom_point(size = 0.05, alpha = 0.3) +
    geom_label(data = cen, aes(x, y, label = paste0(section_id, "\n(", section_id_placeholder, ", n = ", fmt(n), ")")),
               inherit.aes = FALSE, size = 3, fontface = "bold") +
    coord_fixed() + theme_minimal() + guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))) +
    labs(title = title, x = "x (mm)", y = "y (mm)")
  gsave(p, output_file, 10, 8, dpi)
  p
}

## no Seurat object in the export: build one from the flat files (one set per slide)
##   exprMat -> RNA / negprobes / falsecode assays; metadata -> cell metadata; centroids -> FOV
build_seurat_from_flatfiles <- function(files, px_um, ctrl_re) {
  stopifnot("flat files missing (exprMat / metadata)" = length(files$expr) > 0, length(files$meta) == length(files$expr))
  objs <- list()
  for (k in seq_along(files$expr)) {
    stem <- sub("_exprMat_file\\.csv(\\.gz)?$", "", basename(files$expr[k]))
    mf   <- files$meta[grepl(stem, basename(files$meta), fixed = TRUE)][1]
    message("flat files of ", stem, ": reading expression matrix (slow)")
    ex <- fread(files$expr[k]); md <- fread(mf)
    idc <- intersect(c("cell_ID", "cellID"), names(ex))[1]
    if (!"cell" %in% names(md)) md[, cell := paste0("c_", k, "_", fov, "_", get(intersect(c("cell_ID", "cellID"), names(md))[1]))]
    ex <- ex[get(idc) != 0]                                             # cell_ID 0 = transcripts outside cells
    ex[, cell := md$cell[match(paste(fov, get(idc)), paste(md$fov, md[[intersect(c("cell_ID", "cellID"), names(md))[1]]]))]]
    genes <- setdiff(names(ex), c("fov", idc, "cell"))
    m <- Matrix::Matrix(as.matrix(ex[, ..genes]), sparse = TRUE); rownames(m) <- ex$cell; m <- Matrix::t(m)
    neg <- grepl("^(NegPrb|Negative)", genes); fc <- grepl("^(FalseCode|SystemControl)", genes)
    o <- SeuratObject::CreateSeuratObject(counts = m[!neg & !fc, ], assay = "RNA")
    o[["negprobes"]] <- SeuratObject::CreateAssayObject(counts = m[neg, , drop = FALSE])
    o[["falsecode"]] <- SeuratObject::CreateAssayObject(counts = m[fc, , drop = FALSE])
    md <- as.data.frame(md[match(colnames(o), cell)]); rownames(md) <- md$cell
    md$cell_id <- md$cell
    if (!"x_slide_mm" %in% names(md)) md$x_slide_mm <- md$CenterX_global_px * px_um / 1000
    if (!"y_slide_mm" %in% names(md)) md$y_slide_mm <- md$CenterY_global_px * px_um / 1000
    for (a in c("RNA", "negprobes", "falsecode")) {
      md[[paste0("nCount_", a)]]   <- Matrix::colSums(get_counts(o, a))
      md[[paste0("nFeature_", a)]] <- Matrix::colSums(get_counts(o, a) > 0)
    }
    o <- SeuratObject::AddMetaData(o, md[, setdiff(names(md), names(o[[]])), drop = FALSE])
    for (a in c("RNA", "negprobes", "falsecode")) { o[[paste0("nCount_", a)]] <- md[[paste0("nCount_", a)]]; o[[paste0("nFeature_", a)]] <- md[[paste0("nFeature_", a)]] }
    cent <- data.frame(x = md$x_slide_mm, y = md$y_slide_mm, cell = md$cell_id)
    o[[paste0("slide_", k)]] <- SeuratObject::CreateFOV(SeuratObject::CreateCentroids(cent), type = "centroids", assay = "RNA", key = paste0("slide", k, "_"))
    objs[[k]] <- o; rm(ex, m); invisible(gc())
  }
  if (length(objs) == 1) objs[[1]] else merge(objs[[1]], objs[-1])
}


## =============================================================================
## QC 03 low counts (vignette rule min(count, cap percentile)) - AAA functions
## =============================================================================
lc_threshold <- function(x, count, cap) if (is.na(cap)) count else min(count, unname(quantile(x, cap)))
lc_row <- function(x, thr, count, cap, group, probs = c(0.05, 0.10, 0.25, 0.50)) {
  q <- if (is.na(cap)) NA_real_ else unname(quantile(x, cap))
  thr_u <- unique(thr); n <- length(x); nf <- sum(x < thr)
  r <- data.table(group = group, n_cells = n, count_min = count, q_cap = cap,
                  threshold = if (length(thr_u) == 1) thr_u else NA_real_,
                  threshold_source = if (is.na(cap)) "fixed count" else if (length(thr_u) > 1) "per section"
                                     else if (count <= q) "count" else paste0(100 * cap, "th percentile"),
                  n_flagged = nf, pct_flagged = round(100 * nf / n, 2), n_retained = n - nf)
  for (p in probs) set(r, j = sprintf("nCount_RNA_p%02d", round(100 * p)), value = unname(quantile(x, p)))
  r[, `:=`(nCount_RNA_min = min(x), nCount_RNA_mean = round(mean(x), 1), q_value = round(q, 1),
           n_below_count = sum(x < count), pct_below_count = round(100 * sum(x < count) / n, 2),
           flagged_label = paste0(fmt(nf), " of ", fmt(n), " cells flagged"))]
  r
}
lc_hist <- function(x, thr, r, title) {
  hist(log2(x[x > 0]), breaks = 100, xlab = "Log2 counts per cell", ylab = "N cells", main = "")
  abline(v = log2(unique(thr)), col = "red", lwd = 1.5)
  legend("topleft", legend = paste0(r$pct_flagged, "% rejected"))
  thr_txt <- if (is.na(r$threshold)) paste0("thresholds per section: ", paste(round(sort(unique(thr)), 1), collapse = ", "))
             else paste0("threshold = ", round(r$threshold, 1), " counts (", r$threshold_source, ")")
  legend("topright", bty = "n", cex = 0.8, legend = c(thr_txt,
         paste0("< ", r$count_min, " counts: ", fmt(r$n_below_count), " cells (", r$pct_below_count, "%)"),
         if (!is.na(r$q_cap)) paste0(100 * r$q_cap, "th percentile: ", r$q_value, " counts")))
  mtext(title, side = 3, line = 2.0, font = 2, cex = 0.9)
  mtext(r$flagged_label, side = 3, line = 0.7, cex = 0.85)
}


## =============================================================================
## QC 06 nCount / nFeature (vignette 2): mean +- n_sd SD in log10 space
## =============================================================================
nc_nf_flag <- function(nc, nf, n_sd) {
  pos <- nc > 0 & nf > 0
  lc <- log10(nc[pos]); lf <- log10(nf[pos])
  thr <- c(counts_min = round(10^(mean(lc) - n_sd * sd(lc))), counts_max = round(10^(mean(lc) + n_sd * sd(lc))),
           features_min = round(10^(mean(lf) - n_sd * sd(lf))), features_max = round(10^(mean(lf) + n_sd * sd(lf))))
  pass <- nf >= thr[["features_min"]] & nf <= thr[["features_max"]] & nc >= thr[["counts_min"]] & nc <= thr[["counts_max"]]
  list(flag = !pass, thr = thr)
}


## =============================================================================
## QC 08 spatially smoothed SBR (Control script 08, liana kernel), within ONE slide
## =============================================================================
## S = nCount_RNA / n targets, B = nCount_negprobes / n negprobes, both smoothed with
## exp(-d^2 / (2 bw^2)) over the cell + its k nearest neighbours, weights <= cutoff dropped,
## rows scaled to 1; SBR = S_smoothed / (B_smoothed + eps)
smoothed_sbr <- function(x, y, mean_target, mean_neg, bandwidth, weight_cutoff, max_neighbours, eps) {
  n <- length(x); k <- min(max_neighbours, n - 1)
  nn <- dbscan::kNN(cbind(x, y), k = k)
  i <- c(seq_len(n), rep(seq_len(n), k)); j <- c(seq_len(n), as.vector(nn$id)); d <- c(rep(0, n), as.vector(nn$dist))
  w <- exp(-(d^2) / (2 * bandwidth^2)); keep <- w > weight_cutoff
  W <- Matrix::sparseMatrix(i = i[keep], j = j[keep], x = w[keep], dims = c(n, n))
  W <- Matrix::Diagonal(x = 1 / Matrix::rowSums(W)) %*% W
  S <- as.vector(W %*% mean_target); B <- as.vector(W %*% mean_neg)
  data.table(mean_target_smoothed = S, mean_neg_smoothed = B, n_neighbours_used = Matrix::rowSums(W > 0),
             SBR = S / (B + eps), log2_SBR = log2(S / (B + eps)))
}
sbr_bins   <- c("<= -1", "-1 to 0", "0 to 1", "1 to 2", "2 to 3", "> 3")
sbr_colors <- c("<= -1" = "#D73027", "-1 to 0" = "#F46D43", "0 to 1" = "#D9EF8B",
                "1 to 2" = "#A6D96A", "2 to 3" = "#1A9850", "> 3" = "#006837")   # vignette
sbr_cut <- function(v) factor(as.character(cut(v, c(-Inf, -1, 0, 1, 2, 3, Inf), labels = sbr_bins)), levels = sbr_bins)


## =============================================================================
## QC 09 ProSeg (AAA functions): transcripts -> cells, ProSeg arguments, purity per cell
## =============================================================================
cell_keys <- function(md) {
  num_end <- function(v) suppressWarnings(as.integer(sub("^.*_", "", as.character(v))))
  parts <- tstrsplit(md$cell_id, "_", fixed = TRUE)
  out <- list(
    metadata  = if (!is.null(md$cell_ID)) data.table(fov = suppressWarnings(as.integer(as.character(md$fov))),
                                                     cell_ID = num_end(md$cell_ID), seurat_cell = md$cell_id),
    cell_name = if (length(parts) >= 4) data.table(fov = suppressWarnings(as.integer(parts[[length(parts) - 1]])),
                                                   cell_ID = suppressWarnings(as.integer(parts[[length(parts)]])), seurat_cell = md$cell_id))
  Filter(function(k) !is.null(k) && !anyNA(k$fov) && !anyNA(k$cell_ID) && !anyDuplicated(k[, .(fov, cell_ID)]), out)
}

## one <section>_tx_prepared.csv.gz per section of ONE slide (md = that slide's cells)
prepare_transcripts <- function(tx_file, md, out_dir, min_pct = 90, ctrl_re = "^(FalseCode|SystemControl|NegPrb|Negative)") {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  hdr <- names(fread(tx_file, nrows = 0))
  if (!"cell_ID" %in% hdr && "cellID" %in% hdr) message("tx file: cellID used as cell_ID")
  id_col <- intersect(c("cell_ID", "cellID"), hdr)[1]
  need <- c("fov", id_col, "x_global_px", "y_global_px", "target")
  if (anyNA(need) || !all(need %in% hdr)) stop("tx file lacks: ", paste(setdiff(c("fov", "cell_ID", "x_global_px", "y_global_px", "target"), hdr), collapse = ", "))
  message("reading ", tx_file, " (slow: whole slide)")
  tx <- fread(tx_file, select = intersect(c(need, "cell", "z", "CellComp"), hdr))
  if (id_col != "cell_ID") setnames(tx, id_col, "cell_ID")
  tx[, `:=`(fov = as.integer(fov), cell_ID = as.integer(cell_ID))]
  in_cell <- which(tx$cell_ID > 0)
  set.seed(1); smp <- if (length(in_cell) > 1e6) sample(in_cell, 1e6) else in_cell
  keys <- cell_keys(md)
  rate <- vapply(keys, function(k) 100 * nrow(k[tx[smp, .(fov, cell_ID)], on = .(fov, cell_ID), nomatch = NULL]) / length(smp), numeric(1))
  if ("cell" %in% names(tx)) rate <- c(rate, tx_cell_column = 100 * mean(tx$cell[smp] %chin% md$cell_id))
  print(data.table(way = names(rate), pct_in_cell_transcripts_matched = round(rate, 2)))
  if (!length(rate) || max(rate) < min_pct) stop("transcripts could not be linked to the Seurat cells (best ",
                                                 round(max(c(rate, 0)), 1), "% < ", min_pct, "%) - no files written")
  best <- names(rate)[which.max(rate)]
  message("transcripts linked to cells by: ", best)
  if (best == "tx_cell_column") tx[, seurat_cell := fifelse(cell_ID > 0 & cell %chin% md$cell_id, cell, "")]
  else { tx[keys[[best]], on = .(fov, cell_ID), seurat_cell := i.seurat_cell]; tx[is.na(seurat_cell) | cell_ID == 0, seurat_cell := ""] }
  if ("cell" %in% names(tx)) tx[, cell := NULL]
  tx[, section_id := md$section_id[chmatch(seurat_cell, md$cell_id)]]
  cells <- data.table(fov = suppressWarnings(as.integer(as.character(md$fov))), section_id = md$section_id)
  fov_sec <- cells[, .N, by = .(fov, section_id)][order(-N)][!duplicated(fov)]
  tx[is.na(section_id), section_id := fov_sec$section_id[match(fov, fov_sec$fov)]]
  message(fmt(sum(is.na(tx$section_id))), " transcripts in FOVs without cells dropped")
  tx <- tx[!is.na(section_id)]
  n_tx <- tabulate(chmatch(tx[seurat_cell != "" & !grepl(ctrl_re, target), seurat_cell], md$cell_id), nbins = nrow(md))
  pct_same <- round(100 * mean(n_tx == md$nCount_RNA), 2)
  message(pct_same, "% of cells: transcripts in file = nCount_RNA")
  stats <- list()
  for (s in sort(unique(tx$section_id))) {
    d <- tx[section_id == s][, section_id := NULL]; d[, row_id := .I]; setcolorder(d, "row_id")
    fwrite(d, file.path(out_dir, paste0(s, "_tx_prepared.csv.gz")))
    saveRDS(d[, .(row_id, seurat_cell, x_global_px, y_global_px)], file.path(out_dir, paste0(s, "_row_id_lookup.RDS")))
    stats[[s]] <- data.table(section_id = s, n_transcripts = nrow(d), n_in_cells = sum(d$seurat_cell != ""),
                             n_cells_with_transcripts = uniqueN(d$seurat_cell[d$seurat_cell != ""]),
                             linked_by = best, pct_cells_tx_equal_nCount_RNA = pct_same)
    message(s, ": ", fmt(nrow(d)), " transcripts written")
  }
  stats <- rbindlist(stats)
  if (any(stats$n_cells_with_transcripts == 0)) stop("a section has no transcript in a cell")
  stats
}

proseg_args <- function(tx_path, out_path, p, has_z, has_comp, excluded_regex) {
  a <- c(tx_path,
         "--output-transcript-metadata", file.path(out_path, "transcript-metadata.csv"),
         "--output-cell-metadata",       file.path(out_path, "cell-metadata.csv"),
         "--output-spatialdata",         file.path(out_path, "spatialdata.zarr"),
         "--overwrite", "--exclude-spatialdata-transcripts",
         "--transcript-id-column", "row_id",
         "--gene-column", "target", "--x-column", "x_global_px", "--y-column", "y_global_px",
         "--fov-column", "fov",
         "--cell-id-column", "seurat_cell", "--cell-id-unassigned", "",
         "--cell-assignment-column", "cell_ID", "--cell-assignment-unassigned", "0",
         "--non-unique-cell-ids",
         "--excluded-genes", excluded_regex,
         "--coordinate-scale", as.character(p$pixel_size_um))
  a <- if (has_z) c(a, "--z-column", "z") else c(a, "--z-column", "x_global_px", "--ignore-z-coord")
  if (has_comp) a <- c(a, "--compartment-column", "CellComp", "--compartment-nuclear", "Nuclear")
  if (!is.null(p$max_transcript_nucleus_distance)) a <- c(a, "--max-transcript-nucleus-distance", p$max_transcript_nucleus_distance)
  if (!is.null(p$n_threads)) a <- c(a, "--nthreads", p$n_threads)
  a
}
quote_for_shell <- function(x) ifelse(x == "" | grepl("[^A-Za-z0-9_./=-]", x), shQuote(x), x)
proseg_binary <- function(b) {
  b <- path.expand(b)
  if (file.exists(b)) return(b)
  w <- Sys.which("proseg"); if (nzchar(w)) return(unname(w))
  stop("ProSeg not found (", b, ") - install with: cargo install proseg")
}

## purity of every AtoMx cell in one section: share of its evaluable transcripts in ONE ProSeg cell
score_proseg_section <- function(sec, dir_in, dir_raw, p) {
  tm_path <- file.path(dir_raw, sec, "transcript-metadata.csv")
  if (!file.exists(tm_path)) { warning(sec, ": no ProSeg output - skipped"); return(NULL) }
  ps <- fread(tm_path, select = c("transcript_id", "observed_x", "observed_y", "gene", "assignment", "background"))
  lookup <- readRDS(file.path(dir_in, paste0(sec, "_row_id_lookup.RDS")))
  stopifnot(identical(lookup$row_id, seq_len(nrow(lookup))), all(ps$transcript_id >= 1 & ps$transcript_id <= nrow(lookup)))
  idx <- as.integer(ps$transcript_id)
  max_dev <- max(pmax(abs(ps$observed_x - lookup$x_global_px[idx] * p$pixel_size_um),
                      abs(ps$observed_y - lookup$y_global_px[idx] * p$pixel_size_um)))
  if (anyDuplicated(idx) || max_dev > p$coord_tolerance_um) {
    warning(sec, ": linking check failed (max deviation ", signif(max_dev, 3), " um) - skipped"); return(NULL)
  }
  ps[, seurat_cell := lookup$seurat_cell[idx]]
  if (!is.logical(ps$background)) ps[, background := tolower(as.character(background)) %in% c("true", "1")]
  ev <- ps[!is.na(seurat_cell) & seurat_cell != "" & !background & !is.na(assignment)]
  pc <- ev[, .N, by = .(seurat_cell, assignment)]
  out <- pc[, .(n_transcripts_evaluated = sum(N), n_in_top_proseg_cell = max(N), n_proseg_cells_spanned = .N), by = seurat_cell]
  out[, purity := n_in_top_proseg_cell / n_transcripts_evaluated]
  out[n_transcripts_evaluated < p$min_transcripts_eval, purity := NA_real_]
  out[, section_id := sec]
  attr(out, "link") <- data.table(section_id = sec, n_transcripts_proseg = nrow(ps), max_coord_deviation_um = signif(max_dev, 3),
                                  n_evaluable = nrow(ev), n_cells_scored = nrow(out))
  message(sec, ": linked and verified; ", fmt(nrow(out)), " cells scored")
  out
}


## =============================================================================
## combined flags: per-cell table, summaries, maps (QC_COUNTS / script 10 style)
## =============================================================================
build_cell_table <- function(fl, md) {
  d <- data.table(cell_id = md$cell_id, slide = md$slide, section_id = md$section_id, fov = md$fov,
                  x_slide_mm = md$x_slide_mm, y_slide_mm = md$y_slide_mm, nCount_RNA = md$nCount_RNA)
  for (q in names(fl)) set(d, j = q, value = fl[[q]])
  d[, n_QCs := rowSums(.SD), .SDcols = names(fl)]
  removed_by <- rep("", nrow(d))
  for (q in names(fl)) removed_by <- ifelse(fl[[q]], ifelse(removed_by == "", q, paste(removed_by, q, sep = "; ")), removed_by)
  d[, QCs_removed_by := removed_by]
  d[, removed := n_QCs > 0]
  d
}
## the per-section table: n_cells, n_<QC>, total_flag_events, n_removed_independent, pct_removed, n_kept, ...
summarise_cells <- function(d, qcs, section_names) {
  one <- function(x, label) {
    r <- data.table(section_id = label, n_cells = nrow(x))
    for (q in qcs) set(r, j = paste0("n_", q), value = sum(x[[q]]))
    r[, `:=`(total_flag_events = sum(x$n_QCs), n_removed_independent = sum(x$removed),
             pct_removed = round(100 * mean(x$removed), 2), n_kept = sum(!x$removed),
             n_removed_by_1_QC = sum(x$n_QCs == 1), n_removed_by_2_or_more_QCs = sum(x$n_QCs >= 2))]
    r[, removed_label := paste0(fmt(n_removed_independent), " of ", fmt(n_cells), " cells removed")]
    r
  }
  rbind(rbindlist(lapply(section_names, function(s) one(d[section_id == s], s))), one(d, "All sections"))
}
draw_flag_slide <- function(flag, xy, sec, sec_pos, title, verb = "removed") {
  o <- order(flag)
  par(mar = c(0, 0, 2.5, 0))
  plot(xy[o, ], pch = 16, cex = 0.1, asp = 1, axes = FALSE, xlab = "", ylab = "", col = c("grey80", "red")[1 + flag[o]])
  title(paste0(title, ": ", fmt(sum(flag)), " of ", fmt(length(flag)), " cells ", verb, " (", round(100 * mean(flag), 2), "%)"), cex.main = 0.9)
  for (k in seq_len(nrow(sec_pos))) {
    i <- sec == sec_pos$section_id[k]
    text(sec_pos$x[k], sec_pos$y[k], pos = 3, xpd = NA, cex = 0.7, font = 2,
         labels = paste0(sec_pos$section_id[k], ": ", fmt(sum(flag[i])), " of ", fmt(sum(i)), " (", round(100 * mean(flag[i]), 1), "%)"))
  }
}
draw_flag_grid <- function(flag, xy, sec, section_names, title, verb = "removed") {
  op <- par(mfrow = grid_dims(length(section_names)), mar = c(0.5, 0.5, 2.5, 0.5), oma = c(0, 0, 2.5, 0)); on.exit(par(op))
  for (s in section_names) {
    idx <- which(sec == s); o <- idx[order(flag[idx])]
    plot(xy[o, , drop = FALSE], pch = 16, cex = 0.1, asp = 1, axes = FALSE, xlab = "", ylab = "", col = c("grey80", "red")[1 + flag[o]])
    title(paste0(s, ": ", fmt(sum(flag[idx])), " of ", fmt(length(idx)), " ", verb, " (", round(100 * mean(flag[idx]), 1), "%)"), cex.main = 1)
  }
  mtext(paste0(title, ": ", fmt(sum(flag)), " of ", fmt(length(flag)), " cells ", verb, " (", round(100 * mean(flag), 2), "%)"), outer = TRUE, font = 2)
}
save_flag_per_section <- function(flag, xy, sec, section_names, out_dir, tag, title, verb = "removed", dpi = 300) {
  for (s in section_names) {
    idx <- which(sec == s); o <- idx[order(flag[idx])]
    save_png(function() {
      par(mar = c(0, 0, 2, 0))
      plot(xy[o, , drop = FALSE], pch = 16, cex = 0.15, asp = 1, axes = FALSE, xlab = "", ylab = "", col = c("grey80", "red")[1 + flag[o]])
      title(paste0(s, " (", title, "): ", fmt(sum(flag[idx])), " of ", fmt(length(idx)), " cells ", verb,
                   " (", round(100 * mean(flag[idx]), 1), "%)"), cex.main = 0.9)
    }, file.path(out_dir, paste0(s, "_", tag, ".png")), 8, 8, dpi)
  }
}
before_after <- function(flags, w, sec, section_names, unit) {
  sets <- c(flags, list(`All QCs combined (each cell once)` = Reduce(`|`, flags)))
  tab <- rbindlist(lapply(c(section_names, "All sections"), function(s) {
    idx <- if (s == "All sections") rep(TRUE, length(w)) else sec == s
    tot <- sum(w[idx])
    rbindlist(lapply(names(sets), function(q) {
      rm <- sum(w[idx & sets[[q]]])
      data.table(section_id = s, QC = q, before = tot, removed = rm, pct_removed = round(100 * rm / tot, 2), remaining = tot - rm)
    }))
  }))
  setnames(tab, c("before", "removed", "pct_removed", "remaining"), paste0(unit, c("_before", "_removed", "_pct_removed", "_remaining")))
  tab
}
tx_section_png <- function(x, y, removed, title, file, dpi = 300) {
  save_png(function() {
    par(mar = c(0, 0, 2, 0))
    plot(x[!removed], y[!removed], pch = ".", col = "grey80", asp = 1, axes = FALSE, xlab = "", ylab = "", xlim = range(x), ylim = range(y))
    points(x[removed], y[removed], pch = ".", col = "red")
    title(title, cex.main = 0.9)
  }, file, 9, 9, dpi)
}
upset_cells <- function(sets, file) {
  sets <- Filter(function(x) length(x) > 0, sets)
  if (length(sets) < 2) { message("UpSet (cells) skipped: < 2 QCs flag cells"); return(invisible(NULL)) }
  png(png_name(file), width = 14, height = 8, units = "in", res = 300)
  print(UpSetR::upset(UpSetR::fromList(sets), nintersects = NA, order.by = "freq", nsets = length(sets),
                      text.scale = 1.4, mainbar.y.label = "Cells in intersection", sets.x.label = "Cells per QC"))
  dev.off()
}
upset_tx <- function(key_counts, file) {
  n_sets <- uniqueN(unlist(strsplit(key_counts$combo, "&")))
  if (n_sets < 2) { message("UpSet (transcripts) skipped: < 2 QCs flag cells"); return(invisible(NULL)) }
  png(png_name(file), width = 14, height = 8, units = "in", res = 300)
  print(UpSetR::upset(UpSetR::fromExpression(setNames(key_counts$N, key_counts$combo)), nintersects = NA, order.by = "freq",
                      nsets = n_sets, text.scale = 1.4, mainbar.y.label = "Transcripts in intersection", sets.x.label = "Transcripts per QC"))
  dev.off()
}


## =============================================================================
## 7 transcript bands on x-y (QC_COUNTS_transcript_bands_xy.R)
## =============================================================================
band_labels <- function(breaks) c(paste0("<", breaks[1]), paste0(head(breaks, -1), " to <", breaks[-1]), paste0(">=", tail(breaks, 1)))
assign_band <- function(x, breaks) { stopifnot(!anyNA(x)); labs <- band_labels(breaks); factor(labs[findInterval(x, breaks) + 1], levels = labs) }
plot_band_xy <- function(d, cols, n_tab, unit_txt, title, subtitle, legend_title, file,
                         fov_lab = NULL, sec_lab = NULL, pt = 0.35, width = 14, height = 10, dpi = 300) {
  labs <- names(cols)
  leg <- paste0(labs, "  (n = ", fmt(as.integer(n_tab[labs])), " ", unit_txt, ")")
  set.seed(1); d <- d[sample(.N)]
  p <- ggplot(d, aes(x, y, colour = band)) + geom_point(size = pt, shape = 16, stroke = 0) +
    scale_colour_manual(values = cols, breaks = labs, labels = leg, drop = FALSE, name = legend_title) +
    guides(colour = guide_legend(override.aes = list(size = 5))) + coord_fixed() + theme_bw(base_size = 13) +
    theme(panel.grid = element_blank(), plot.title = element_text(face = "bold"), legend.title = element_text(face = "bold")) +
    labs(title = title, subtitle = subtitle, x = "x (mm)", y = "y (mm)")
  if (!is.null(fov_lab)) p <- p + geom_label(data = fov_lab, aes(x, y, label = label), inherit.aes = FALSE, size = 1.8, lineheight = 0.8,
                                             label.padding = grid::unit(0.05, "lines"), fill = scales::alpha("white", 0.8), colour = "black")
  if (!is.null(sec_lab)) p <- p + geom_text(data = sec_lab, aes(x, y, label = label), inherit.aes = FALSE, vjust = -0.6, fontface = "bold", size = 4)
  gsave(p, file, width, height, dpi)
}


## =============================================================================
## filtered Seurat object (Control script 11): kept cells' counts + metadata, control
## assays, centroids of every slide image; checked against the original
## =============================================================================
build_filtered_object <- function(obj, keep_cells, md_all, ctrl_counts, rna_all, centroids_by_image) {
  md_keep <- md_all[keep_cells, , drop = FALSE]
  o <- SeuratObject::CreateSeuratObject(counts = rna_all[, keep_cells], assay = "RNA", meta.data = md_keep)
  for (a in names(ctrl_counts)) o[[a]] <- SeuratObject::CreateAssayObject(counts = ctrl_counts[[a]][, keep_cells, drop = FALSE])
  for (img in names(centroids_by_image)) {
    ce <- centroids_by_image[[img]]; ce <- ce[ce$cell %in% keep_cells, c("x", "y", "cell")]
    if (nrow(ce)) o[[img]] <- SeuratObject::CreateFOV(coords = SeuratObject::CreateCentroids(ce), type = "centroids",
                                                      assay = "RNA", key = paste0(gsub("[^A-Za-z0-9]", "", img), "_"))
  }
  o@meta.data <- md_keep
  rf <- get_counts(o, "RNA")
  stopifnot("cells differ" = identical(colnames(o), keep_cells),
            "RNA counts differ" = same_counts(rf, rna_all[, keep_cells]),
            "nCount_RNA differs" = all(Matrix::colSums(rf) == md_keep$nCount_RNA),
            "metadata differs" = identical(o[[]], md_keep))
  for (a in names(ctrl_counts))
    stopifnot("control counts differ" = same_counts(get_counts(o, a), ctrl_counts[[a]][, keep_cells, drop = FALSE]))
  o
}
