#!/usr/bin/env Rscript
# ============================================================================
#  Visualization wrapper : Drosophila pySCENIC results
# ============================================================================
#  The plotting functions themselves are the untouched originals from
#    ~/OL_OPC/pySCENIC/pySCENIC_from_sjx/Scenic_plotV.R
#  (ana_scenic / rss_plot / heatmap_plot).  This file only adds a small
#  driver that saves every figure to disk, because the originals return
#  grobs / Heatmap objects instead of writing files.
#
#  Usage:
#    Rscript test2/basic_code/R/plotting/Scenic_plot_fly.R \
#      --qs test2/output_fly/scenic_fly.qs \
#      --out test2/output_fly \
#      --group-by fly_major_annotation
#
#  Products (in <out>/figures):
#    rss_rank_<group>.pdf        RSS rank plot, one per cell type
#    rss_dotplot_all.pdf         AUCell::plotRSS dot plot, all cell types
#    heatmap_global.pdf          average regulon activity, all cell types
#    heatmap_specific.pdf        top specific regulons per cell type
#  Products (in <out>/tables):
#    regulon_RSS_by_celltype.csv
# ============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(qs)
  library(tictoc)
  library(ggplot2)
  library(dplyr)
  library(grid)
})

plot_lib <- Sys.getenv(
  "SCENIC_PLOT_LIB",
  "/data/home/shimw/OL_OPC/pySCENIC/pySCENIC_from_sjx/Scenic_plotV.R"
)
if (!file.exists(plot_lib)) stop("Scenic_plotV.R not found: ", plot_lib)
source(plot_lib)

# Scenic_plotV.R calls `plotRSS()` unqualified in its dot-plot branch.  That
# function lives in SCENIC (not AUCell, despite the comment in the original),
# so bind it in the global environment where the sourced functions look it up.
plotRSS <- SCENIC::plotRSS

# Cell-type order shared by every figure in test2 (Glia first, GABAergic last).
PREFERRED_CELLTYPES <- c("Glia", "Kenyon", "Monoaminergic", "OPN",
                         "fru", "Cholinergic", "GABAergic")

#' Save a pheatmap object (returned by heatmap_plot) to PDF / PNG
#' @param p pheatmap object.
#' @param path output file.
#' @param width,height inches.
#' @keywords internal
.save_pheatmap <- function(p, path, width = 7, height = 8) {
  pdf(path, width = width, height = height)
  grid.draw(p$gtable)
  dev.off()
  invisible(path)
}

#' Save a gtable / ggplot object (returned by rss_plot) to PDF
#' @param p object with a `gtable` element or a ggplot.
#' @param path output file.
#' @param width,height inches.
#' @keywords internal
.save_grob <- function(p, path, width = 7, height = 5) {
  # SCENIC::plotRSS returns list(plot=, df=, rowOrder=); unwrap the ggplot.
  if (is.list(p) && !inherits(p, "gtable") && !is.null(p$plot)) p <- p$plot
  pdf(path, width = width, height = height)
  if (inherits(p, "ggplot")) {
    print(p)
  } else if (!is.null(p$gtable)) {
    grid.draw(p$gtable)
  } else {
    grid.draw(p)
  }
  dev.off()
  invisible(path)
}

#' @title Run the standard downstream plots for a fly pySCENIC object
#' @param qs_path qs file written by run_scenic_fly.R (has `scenic` assay).
#' @param out_dir output folder (figures/ and tables/ are created inside).
#' @param group_by metadata column used to group cells
#'   (default `fly_major_annotation`).
#' @param topN number of regulons labelled in the RSS rank plot.
#' @param top_s number of specific regulons per group in the Specific heatmap.
#' @return list of figure paths (invisibly).
#' @export
run_fly_scenic_plots <- function(qs_path,
                                 out_dir,
                                 group_by = "fly_major_annotation",
                                 topN = 10,
                                 top_s = 3) {

  if (!file.exists(qs_path)) stop("Object not found: ", qs_path)
  if (!group_by %in% c("fly_major_annotation", "fly_annotation")) {
    message("Note: group_by = ", group_by,
            " - make sure this column exists in the metadata.")
  }

  fig_dir <- file.path(out_dir, "figures")
  tab_dir <- file.path(out_dir, "tables")
  dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

  message("Loading ", qs_path)
  sce <- qread(qs_path)
  if (!"scenic" %in% Assays(sce)) stop("No `scenic` assay in ", qs_path)

  # --- cell-type order ----------------------------------------------------
  # heatmap_plot() groups cells with Idents(), which follows factor levels,
  # so hand it a factor column whose levels are PREFERRED_CELLTYPES (only the
  # levels that are actually present, to avoid empty groups).
  group_pref <- ".group_pref_order"
  group_values <- as.character(sce@meta.data[[group_by]])
  pref_levels <- intersect(PREFERRED_CELLTYPES, unique(group_values))
  if (length(pref_levels) == 0L) {
    stop("None of PREFERRED_CELLTYPES found in column '", group_by, "'")
  }
  sce@meta.data[[group_pref]] <- factor(group_values, levels = pref_levels)
  message("Cell-type order: ", paste(pref_levels, collapse = " > "))

  # --- RSS ---------------------------------------------------------------
  rss <- ana_scenic(sce, group_by = group_by, output_dir = tab_dir)
  # calcRSS() returns the groups in its own order; force PREFERRED_CELLTYPES.
  rss <- rss[, intersect(PREFERRED_CELLTYPES, colnames(rss)), drop = FALSE]
  write.csv(as.data.frame(rss),
            file.path(tab_dir, "regulon_RSS_by_celltype.csv"))

  produced <- character()

  # --- rank plot, one per group ------------------------------------------
  for (g in colnames(rss)) {
    p <- rss_plot(rss, model = "rank", show_group = g, topN = topN)
    f <- file.path(fig_dir, paste0("rss_rank_", gsub("[^A-Za-z0-9]+", "_", g), ".pdf"))
    produced <- c(produced, .save_grob(p, f, width = 7, height = 5))
  }

  # --- dot plot over all groups ------------------------------------------
  dot <- try(rss_plot(rss, model = "dotplot"), silent = TRUE)
  if (!inherits(dot, "try-error")) {
    produced <- c(produced,
                  .save_grob(dot, file.path(fig_dir, "rss_dotplot_all.pdf"),
                             width = 10, height = 9))
  } else {
    warning("RSS dot plot failed: ", dot)
  }

  # --- heatmaps -----------------------------------------------------------
  hm <- heatmap_plot(sce, group_by = group_pref, model = "global")
  f <- file.path(fig_dir, "heatmap_global.pdf")
  pdf(f, width = 8, height = 10)
  ComplexHeatmap::draw(hm)
  dev.off()
  produced <- c(produced, f)

  ps <- heatmap_plot(sce, group_by = group_pref, model = "Specific", top_s = top_s)
  produced <- c(produced,
                .save_pheatmap(ps, file.path(fig_dir, "heatmap_specific.pdf"),
                               width = 8, height = 10))

  message("Figures written to: ", fig_dir)
  invisible(produced)
}

# --- CLI --------------------------------------------------------------------
if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  get_arg <- function(flag, default = NULL) {
    hit <- which(args == flag)
    if (length(hit) == 0L) return(default)
    if (hit[1] == length(args)) stop("Missing value after ", flag)
    args[hit[1] + 1L]
  }
  qs_path  <- get_arg("--qs", NULL)
  out_dir  <- get_arg("--out", if (!is.null(qs_path)) dirname(qs_path) else NULL)
  group_by <- get_arg("--group-by", "fly_major_annotation")
  topN     <- as.integer(get_arg("--topN", 10))
  top_s    <- as.integer(get_arg("--top-s", 3))
  if (is.null(qs_path) || is.null(out_dir)) {
    stop("Usage: Rscript Scenic_plot_fly.R --qs <scenic_fly.qs> --out <dir>")
  }
  run_fly_scenic_plots(qs_path, out_dir, group_by, topN, top_s)
}
