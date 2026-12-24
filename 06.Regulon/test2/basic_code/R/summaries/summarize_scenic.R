#!/usr/bin/env Rscript
# ============================================================================
#  Quick summary of a finished pySCENIC run (fly)
# ============================================================================
#  Usage:
#    Rscript test2/basic_code/R/summaries/summarize_scenic.R --qs test2/output_fly/scenic_fly.qs \
#      --out test2/output_fly --group-by fly_major_annotation
#
#  Writes (in <out>/tables):
#    regulon_activity_by_celltype.csv   mean AUC, regulon x cell type
#    top_regulons_by_celltype.csv       top 5 regulons per cell type
#    regulon_basic_stats.csv            targets / motifs / NES / detection
#  and prints the same information to stdout.
# ============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(qs)
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  hit <- which(args == flag)
  if (length(hit) == 0L) return(default)
  args[hit[1] + 1L]
}

qs_path  <- get_arg("--qs", file.path("test2", "output_fly", "scenic_fly.qs"))
out_dir  <- get_arg("--out", dirname(qs_path))
group_by <- get_arg("--group-by", "fly_major_annotation")

tab_dir <- file.path(out_dir, "tables")
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

# The GMT names and therefore the AUCell column names keep a trailing comma and
# sometimes a newline ("Atf3(+),\n"), so compare on a cleaned identifier.
norm_id <- function(x) sub("[[:space:],]+$", "", trimws(x))

# --- AUC matrix -------------------------------------------------------------
auc <- fread(file.path(out_dir, "auc_mtx.csv"))          # cells x regulons
cells <- auc[[1]]
regulons <- setdiff(colnames(auc), names(auc)[1])
auc_mat <- as.matrix(auc[, ..regulons])
rownames(auc_mat) <- cells
cat("regulons:", ncol(auc_mat), "| cells:", nrow(auc_mat), "\n")

# --- cell type labels -------------------------------------------------------
sce <- qread(qs_path)
keep <- intersect(cells, colnames(sce))
if (length(keep) < length(cells)) {
  message("AUC matrix has ", length(cells), " cells but the object has ",
          length(keep), " of them; keeping the intersection.")
  auc_mat <- auc_mat[keep, , drop = FALSE]
  cells <- keep
}
lab <- as.character(sce@meta.data[cells, group_by, drop = TRUE])
names(lab) <- cells

# --- mean activity per cell type -------------------------------------------
groups <- sort(unique(lab[!is.na(lab)]))
mean_auc <- sapply(groups, function(g) {
  colMeans(auc_mat[names(lab)[lab == g], , drop = FALSE])
})
mean_auc <- as.data.frame(mean_auc, check.names = FALSE)
mean_auc <- cbind(regulon = norm_id(rownames(mean_auc)), mean_auc)
fwrite(mean_auc, file.path(tab_dir, "regulon_activity_by_celltype.csv"))

# --- top 5 regulons per cell type ------------------------------------------
top <- rbindlist(lapply(groups, function(g) {
  v <- mean_auc[[g]]
  idx <- order(v, decreasing = TRUE)[seq_len(min(5, length(v)))]
  data.table(cell_type = g, rank = seq_along(idx),
             regulon = mean_auc$regulon[idx], mean_auc = round(v[idx], 4))
}))
fwrite(top, file.path(tab_dir, "top_regulons_by_celltype.csv"))
cat("\nTop regulons per cell type:\n")
print(top, nrows = 60)

# --- basic regulon stats ----------------------------------------------------
tfs <- fread(file.path(out_dir, "tfs_target.tsv"))
sizes <- unique(tfs[, .(regulon = paste0(tf, "(+)"), tf, target_gene)])[
  , .(n_targets = .N), by = .(regulon, tf)]
stats <- sizes[, .(regulon, tf, n_targets)]
auc_ids <- norm_id(colnames(auc_mat))
stats[, detection := vapply(regulon, function(r) {
  j <- which(auc_ids == r)
  if (length(j) == 0L) return(NA_real_)
  mean(auc_mat[, j[1]] > 0.05) * 100
}, numeric(1))]
fwrite(stats, file.path(tab_dir, "regulon_basic_stats.csv"))
cat("\nregulon size summary:\n")
print(summary(stats$n_targets))
cat("median detection (% cells AUC > 0.05):", median(stats$detection, na.rm = TRUE),
    "| regulons without an AUC column:", sum(is.na(stats$detection)), "\n")
