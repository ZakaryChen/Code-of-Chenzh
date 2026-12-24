#!/usr/bin/env Rscript
# ============================================================================
#  Runner : Drosophila pySCENIC on the whole dataset (no per-cell-type split)
# ============================================================================
#  Usage:
#    Rscript test2/basic_code/R/runners/run_scenic_fly.R                       # 64 cores, all cells
#    Rscript test2/basic_code/R/runners/run_scenic_fly.R --ncores 32 --force
#    Rscript test2/basic_code/R/runners/run_scenic_fly.R --input <rds> --out <dir>
#
#  Products (all in --out, default test2/output_fly):
#    expression_mtx.loom           step 0
#    expression_mtx.adjacencies.tsv step 1 (GRNBoost2, 1000 trees, seed 717)
#    regulons.gmt                  step 2 (cisTarget dm6 pruning)
#    auc_mtx.csv                   step 3 (AUCell)
#    tfs_target.tsv                step 4 (TF / target_gene)
#    scenic_fly.qs                 Seurat object with the `scenic` assay
# ============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(qs)
})

# --- locate this script so that "source()" works from any working directory --
script_file <- sub("^--file=", "",
                   grep("^--file=", commandArgs(FALSE), value = TRUE))
script_dir <- if (length(script_file) > 0L) {
  dirname(normalizePath(script_file[1]))
} else {
  getwd()
}

source(local({
  cand <- c(file.path(script_dir, "..", "scenic_functions", "Scenic_anaV_fly.R"),
            file.path(Sys.getenv("TEST2_ROOT",
                                "/data/home/shimw/SIBE/final_vision/06.Regulon/test2"), "basic_code/R/scenic_functions/Scenic_anaV_fly.R"))
  hit <- cand[file.exists(cand)]
  if (length(hit) == 0L) stop("cannot locate Scenic_anaV_fly.R; set TEST2_ROOT")
  hit[1]
}))

# --- tiny CLI helper --------------------------------------------------------
get_arg <- function(flag, default = NULL) {
  args <- commandArgs(trailingOnly = TRUE)
  hit <- which(args == flag)
  if (length(hit) == 0L) return(default)
  if (hit[1] == length(args)) stop("Missing value after ", flag)
  args[hit[1] + 1L]
}

has_flag <- function(flag) flag %in% commandArgs(trailingOnly = TRUE)

# --- parameters -------------------------------------------------------------
defaults   <- fly_scenic_defaults()
input_rds  <- get_arg("--input", defaults$input_rds)
out_dir    <- get_arg("--out", file.path(script_dir, "output_fly"))
ncores     <- as.integer(get_arg("--ncores", 64))
seed       <- as.integer(get_arg("--seed", 717))
force      <- has_flag("--force")

message("=== Drosophila pySCENIC (whole dataset) ===")
message("input  : ", input_rds)
message("output : ", out_dir)
message("cores  : ", ncores, " | seed: ", seed, " | force: ", force)

if (!file.exists(input_rds)) stop("Input object not found: ", input_rds)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# --- run --------------------------------------------------------------------
t_start <- Sys.time()

sce <- readRDS(input_rds)
message("Loaded Seurat object: ", nrow(sce), " genes x ", ncol(sce), " cells")
message("Assays: ", paste(Assays(sce), collapse = ", "))

sce <- run_scenic_fly(
  seurat_obj = sce,
  output_dir = out_dir,
  ncores     = ncores,
  seed       = seed,
  force      = force
)

t_end <- Sys.time()
message("Total run time: ",
        format(round(difftime(t_end, t_start, units = "mins"), 1)), " min")

# --- save -------------------------------------------------------------------
sce <- DietSeurat(sce, assays = c("RNA", "scenic"))
qs_path <- file.path(out_dir, "scenic_fly.qs")
message("Saving Seurat object -> ", qs_path)
qsave(sce, qs_path, nthreads = 8)

message("Done.")
message("scenic assay: ", nrow(sce[["scenic"]]), " regulons x ",
        ncol(sce[["scenic"]]), " cells")
