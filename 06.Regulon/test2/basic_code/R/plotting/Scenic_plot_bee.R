#!/usr/bin/env Rscript
# ============================================================================
#  Visualization wrapper : honeybee pySCENIC results
# ============================================================================
#  The plotting functions themselves are the untouched originals from
#    ~/OL_OPC/pySCENIC/pySCENIC_from_sjx/Scenic_plotV.R
#  (ana_scenic / rss_plot / heatmap_plot).  This file only reuses the fly driver
#  in Scenic_plot_fly.R with the bee metadata column.
#
#  Usage:
#    Rscript test2/basic_code/R/plotting/Scenic_plot_bee.R \
#      --qs test2/output_bee/scenic_bee.qs \
#      --out test2/output_bee \
#      --group-by bee_major_annotation
# ============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(qs)
  library(tictoc)
  library(ggplot2)
  library(dplyr)
  library(grid)
})

script_file <- sub("^--file=", "",
                   grep("^--file=", commandArgs(FALSE), value = TRUE))
script_dir <- if (length(script_file) > 0L) {
  dirname(normalizePath(script_file[1]))
} else {
  getwd()
}

# Scenic_plot_fly.R only runs its CLI block when it is the top-level script,
# so sourcing it here just gives us run_fly_scenic_plots() and its helpers.
source(local({
  cand <- c(file.path(script_dir, "..", "plotting", "Scenic_plot_fly.R"),
            file.path(Sys.getenv("TEST2_ROOT",
                                "/data/home/shimw/SIBE/final_vision/06.Regulon/test2"), "basic_code/R/plotting/Scenic_plot_fly.R"))
  hit <- cand[file.exists(cand)]
  if (length(hit) == 0L) stop("cannot locate Scenic_plot_fly.R; set TEST2_ROOT")
  hit[1]
}))

## only run as a CLI: sourcing this file must just define wrappers
if (sys.nframe() == 0L) {
  get_arg <- function(flag, default = NULL) {
    args <- commandArgs(trailingOnly = TRUE)
    hit <- which(args == flag)
    if (length(hit) == 0L) return(default)
    if (hit[1] == length(args)) stop("Missing value after ", flag)
    args[hit[1] + 1L]
  }

  qs_path  <- get_arg("--qs", file.path(script_dir, "output_bee/scenic_bee.qs"))
  out_dir  <- get_arg("--out", dirname(qs_path))
  group_by <- get_arg("--group-by", "bee_major_annotation")
  topN     <- as.integer(get_arg("--topN", 10))
  top_s    <- as.integer(get_arg("--top-s", 3))

  run_fly_scenic_plots(
    qs_path  = qs_path,
    out_dir  = out_dir,
    group_by = group_by,
    topN     = topN,
    top_s    = top_s
  )
}
