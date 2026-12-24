#!/usr/bin/env Rscript
# Per-group specificity of regulons (same rule as Scenic_plotV.R heatmap_plot
# model="Specific": z-score across groups, then z minus the median of the
# other groups) written to a table so it can be quoted in the report.
suppressPackageStartupMessages({
  library(Seurat); library(qs); library(data.table)
})
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default) {
  hit <- which(args == flag)
  if (!length(hit)) return(default)
  args[hit[1] + 1L]
}
qs_path  <- get_arg("--qs", "output_fly/scenic_fly.qs")
out_dir  <- get_arg("--out", "output_fly")
group_by <- get_arg("--group-by", "fly_major_annotation")
top_s    <- as.integer(get_arg("--top", "3"))

sce <- qread(qs_path)
auc <- LayerData(sce, assay = "scenic", layer = "counts")
lab <- as.character(sce@meta.data[[group_by]])
names(lab) <- colnames(sce)

groups <- sort(unique(lab[!is.na(lab)]))
mean_auc <- sapply(groups, function(g) rowMeans(auc[, names(lab)[lab == g], drop = FALSE]))
z <- t(scale(t(mean_auc)))                 # z across groups per regulon
z[is.na(z)] <- 0
spec <- sapply(seq_along(groups), function(i) {
  z[, i] - apply(z[, -i, drop = FALSE], 1, median)
})
colnames(spec) <- groups
rownames(spec) <- rownames(mean_auc)

top <- rbindlist(lapply(groups, function(g) {
  v <- spec[, g]
  idx <- order(v, decreasing = TRUE)[seq_len(min(top_s, length(v)))]
  data.table(cell_type = g, rank = seq_along(idx),
             regulon = rownames(spec)[idx],
             specificity = round(v[idx], 3),
             mean_auc = round(mean_auc[idx, g], 4))
}))
dir.create(file.path(out_dir, "tables"), showWarnings = FALSE, recursive = TRUE)
fwrite(top, file.path(out_dir, "tables", "specific_regulons_by_celltype.csv"))
fwrite(data.table(regulon = rownames(spec), as.data.table(round(spec, 3))),
       file.path(out_dir, "tables", "regulon_specificity_scores.csv"))
print(top)
