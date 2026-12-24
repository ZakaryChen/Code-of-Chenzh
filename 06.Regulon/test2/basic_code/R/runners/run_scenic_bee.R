#!/usr/bin/env Rscript
# ============================================================================
#  Runner : honeybee pySCENIC (all cells, dm6 orthologue namespace)
# ============================================================================
#  Usage:
#    # phase 1 : map + filter + loom + tf list   (no GRN)
#    Rscript test2/basic_code/R/runners/run_scenic_bee.R --prep-only
#    # phase 2 : fork-pool GRNBoost2
#    test2/basic_code/shell/run_grn_pool_bee.sh
#    # phase 3 : cisTarget -> AUCell -> scenic assay
#    Rscript test2/basic_code/R/runners/run_scenic_bee.R
#
#  Products (all in --out, default test2/output_bee):
#    bee_to_fly_gene_map_used.tsv  orthologue mapping actually applied
#    bee_ortholog_mapping_stats.tsv
#    expression_mtx.loom           step 0
#    expression_mtx.adjacencies.tsv step 1 (fork-pool GRNBoost2)
#    regulons.gmt                  step 2 (cisTarget dm6)
#    auc_mtx.csv                   step 3 (AUCell)
#    tfs_target.tsv                step 4
#    scenic_bee.qs                 Seurat object with the `scenic` assay
# ============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(qs)
})

script_file <- sub("^--file=", "",
                   grep("^--file=", commandArgs(FALSE), value = TRUE))
script_dir <- if (length(script_file) > 0L) {
  dirname(normalizePath(script_file[1]))
} else {
  getwd()
}

source(local({
  cand <- c(file.path(script_dir, "..", "scenic_functions", "Scenic_anaV_bee.R"),
            file.path(Sys.getenv("TEST2_ROOT",
                                "/data/home/shimw/SIBE/final_vision/06.Regulon/test2"), "basic_code/R/scenic_functions/Scenic_anaV_bee.R"))
  hit <- cand[file.exists(cand)]
  if (length(hit) == 0L) stop("cannot locate Scenic_anaV_bee.R; set TEST2_ROOT")
  hit[1]
}))

get_arg <- function(flag, default = NULL) {
  args <- commandArgs(trailingOnly = TRUE)
  hit <- which(args == flag)
  if (length(hit) == 0L) return(default)
  if (hit[1] == length(args)) stop("Missing value after ", flag)
  args[hit[1] + 1L]
}
has_flag <- function(flag) flag %in% commandArgs(trailingOnly = TRUE)

defaults  <- bee_scenic_defaults()
input_rds <- get_arg("--input", defaults$input_rds)
out_dir   <- get_arg("--out", file.path(script_dir, "output_bee"))
ncores    <- as.integer(get_arg("--ncores", 96))
seed      <- as.integer(get_arg("--seed", 717))
force     <- has_flag("--force")
prep_only <- has_flag("--prep-only")
group_by  <- get_arg("--group-by", defaults$group_by)
keep_unann <- has_flag("--keep-unannotated")
drop_unann <- if (keep_unann) FALSE else defaults$drop_unannotated

message("=== Apis mellifera pySCENIC (whole dataset, dm6 orthologue space) ===")
message("input  : ", input_rds)
message("output : ", out_dir)
message("group  : ", group_by, " | drop Unannotated: ", drop_unann)
message("cores  : ", ncores, " | seed: ", seed, " | force: ", force,
        " | prep-only: ", prep_only)

if (!file.exists(input_rds)) stop("Input object not found: ", input_rds)
if (!group_by %in% colnames(readRDS(input_rds)@meta.data)) {
  stop("Grouping column not found in the object: ", group_by)
}
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

sce <- load_bee_object(input_rds, defaults$major_field, drop_unannotated = drop_unann)

if (prep_only) {
  t_start <- Sys.time()
  prep <- prep_scenic_bee(sce, out_dir)
  message("Prep done in ",
          format(round(difftime(Sys.time(), t_start, units = "mins"), 1)), " min")
  message("Next: test2/basic_code/shell/run_grn_pool_bee.sh")
  quit(save = "no", status = 0)
}

t_start <- Sys.time()
message("Running cisTarget -> AUCell -> scenic assay (loom/GRN are cached)")
sce <- run_scenic_bee(
  seurat_obj = sce,
  output_dir = out_dir,
  ncores     = ncores,
  seed       = seed,
  force      = force
)
message("Total run time: ",
        format(round(difftime(Sys.time(), t_start, units = "mins"), 1)), " min")

sce <- DietSeurat(sce, assays = c("RNA", "scenic"))
sce@misc$scenic_group_by <- group_by
sce@misc$scenic_input <- input_rds
qs_path <- file.path(out_dir, "scenic_bee.qs")
message("Saving Seurat object -> ", qs_path)
qsave(sce, qs_path, nthreads = 8)

message("Done.")
message("scenic assay: ", nrow(sce[["scenic"]]), " regulons x ",
        ncol(sce[["scenic"]]), " cells")
