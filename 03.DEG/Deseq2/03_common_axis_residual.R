suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggrepel)
})

input_file <- path.expand(
  "~/SIBE/final_vision/03.DEG/Deseq2/01_output_basic/All_celltypes_DESeq2_pseudobulk.txt"
)
outdir <- path.expand(
  "~/SIBE/final_vision/03.DEG/Deseq2/03_common_axis_residual"
)
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

deg <- read.delim(input_file, check.names = FALSE, stringsAsFactors = FALSE)
celltype_order <- c("Glia", "Kenyon", "Monoaminergic", "OPN", "fru","Cholinergic", "GABAergic")
celltypes <- celltype_order[celltype_order %in% unique(deg$Cell_type)]

wide <- deg %>%
  dplyr::select(Gene, Cell_type, log2FoldChange, padj) %>%
  tidyr::pivot_wider(
    names_from = Cell_type,
    values_from = c(log2FoldChange, padj),
    names_sep = "::"
  )

lfc_cols <- paste0("log2FoldChange::", celltypes)
padj_cols <- paste0("padj::", celltypes)

complete <- wide[complete.cases(wide[, c("Gene", lfc_cols, padj_cols)]), ]
lfc <- as.matrix(complete[, lfc_cols])
padj <- as.matrix(complete[, padj_cols])
rownames(lfc) <- complete$Gene
rownames(padj) <- complete$Gene
colnames(lfc) <- celltypes
colnames(padj) <- celltypes

common_lfc <- apply(lfc, 1, median)
residual <- sweep(lfc, 1, common_lfc, "-")
significant <- !is.na(padj) & padj < 0.05
is_deg <- significant & abs(lfc) > 1

n_sig <- rowSums(significant)
n_deg <- rowSums(is_deg)
all_sig <- n_sig == length(celltypes)
all_deg <- n_deg == length(celltypes)
all_up <- all_deg & rowSums(lfc > 0) == length(celltypes)
all_down <- all_deg & rowSums(lfc < 0) == length(celltypes)

direction_class <- dplyr::case_when(
  all_up ~ "All seven: Honeybee higher",
  all_down ~ "All seven: Drosophila higher",
  all_deg ~ "All seven: direction discordant",
  n_deg == 1 ~ "One cell type only",
  TRUE ~ "Partial sharing"
)

max_abs_residual <- apply(abs(residual), 1, max)
celltype_max_residual <- colnames(residual)[apply(abs(residual), 1, which.max)]

gene_table <- data.frame(
  Gene = rownames(lfc),
  common_median_log2FC = common_lfc,
  residual_SD = apply(residual, 1, sd),
  max_abs_residual = max_abs_residual,
  celltype_max_residual = celltype_max_residual,
  n_celltypes_padj005 = n_sig,
  n_celltypes_DEG = n_deg,
  all_seven_significant = all_sig,
  all_seven_DEG = all_deg,
  direction_class = direction_class,
  stringsAsFactors = FALSE
)
gene_table <- gene_table[order(
  gene_table$common_median_log2FC,
  decreasing = TRUE
), ]

write.csv(
  gene_table,
  file.path(outdir, "common_axis_gene_effects.csv"),
  row.names = FALSE
)

residual_summary <- do.call(rbind, lapply(celltypes, function(ct) {
  r <- residual[, ct]
  data.frame(
    Cell_type = ct,
    n_genes = length(r),
    mean_abs_residual = mean(abs(r)),
    median_abs_residual = median(abs(r)),
    residual_SD = sd(r),
    n_abs_residual_gt1 = sum(abs(r) > 1),
    n_abs_residual_gt2 = sum(abs(r) > 2),
    fraction_abs_residual_gt1 = mean(abs(r) > 1),
    stringsAsFactors = FALSE
  )
}))
residual_summary$mean_correlation_with_other_celltypes <- vapply(
  celltypes,
  function(ct) mean(cor(lfc)[ct, setdiff(celltypes, ct)]),
  numeric(1)
)
residual_summary <- residual_summary %>%
  dplyr::arrange(dplyr::desc(mean_abs_residual))
write.csv(
  residual_summary,
  file.path(outdir, "celltype_residual_summary.csv"),
  row.names = FALSE
)

pca <- prcomp(t(residual), center = TRUE, scale. = FALSE)
pca_var <- 100 * pca$sdev^2 / sum(pca$sdev^2)
pca_df <- data.frame(
  Cell_type = rownames(pca$x),
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2],
  stringsAsFactors = FALSE
)
write.csv(pca_df, file.path(outdir, "celltype_residual_PCA.csv"), row.names = FALSE)

summary_table <- data.frame(
  metric = c(
    "common_gene_set_before_expression_filter",
    "genes_in_union_of_DESeq2_results",
    "complete_genes_across_all_seven_celltypes",
    "all_seven_padj_lt_0.05",
    "all_seven_DEG_abs_log2FC_gt_1",
    "all_seven_DEG_Honeybee_higher",
    "all_seven_DEG_Drosophila_higher",
    "all_seven_DEG_direction_discordant",
    "one_celltype_only_DEG",
    "Glia_mean_correlation_with_others",
    "PCA1_variance_percent",
    "PCA2_variance_percent"
  ),
  value = c(
    length(readLines(path.expand(
      "~/SIBE/final_vision/03.DEG/Deseq2/01_output_basic/common_genes_used.txt"
    ))),
    length(unique(deg$Gene)),
    nrow(lfc),
    sum(all_sig),
    sum(all_deg),
    sum(all_up),
    sum(all_down),
    sum(all_deg & !all_up & !all_down),
    sum(n_deg == 1),
    mean(cor(lfc)["Glia", setdiff(celltypes, "Glia")]),
    pca_var[1],
    pca_var[2]
  )
)
write.csv(summary_table, file.path(outdir, "common_axis_summary.csv"), row.names = FALSE)


celltype_colors <- c(
  Glia = "#A8D5BA",
  Kenyon = "#9CC3E0",
  Monoaminergic = "#D73027",
  OPN = "#3789C3",
  fru = "#FF7F00",
  Cholinergic = "#AA2F46",
  GABAergic = "#F4DDA4"
)

## ------------------------------------------------------------------
## Cell-type residual magnitude
## ------------------------------------------------------------------
bar_df <- residual_summary
bar_df$Cell_type <- factor(bar_df$Cell_type, levels = bar_df$Cell_type)

p_c <- ggplot(bar_df, aes(x = Cell_type, y = mean_abs_residual, fill = Cell_type)) +
  geom_col(width = 0.72) +
  geom_text(
    aes(label = paste0(">1: ", n_abs_residual_gt1)),
    vjust = -0.35, size = 2.8
  ) +
  scale_fill_manual(values = celltype_colors) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(
    x = NULL,
    y = "Mean absolute residual log2FC",
    title = "C  Cell-type residual magnitude",
    subtitle = "Residual = cell-type log2FC - seven-type median"
  ) +
  theme_classic(base_size = 10) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 35, hjust = 1)
  )

ggsave(
  file.path(outdir, "residual_magnitude.pdf"),
  p_c, width = 6, height = 4.5, units = "in"
)

## ------------------------------------------------------------------
##  Residual programme space
## ------------------------------------------------------------------
p_d <- ggplot(pca_df, aes(x = PC1, y = PC2, colour = Cell_type)) +
  geom_hline(yintercept = 0, colour = "grey85", linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = "grey85", linewidth = 0.3) +
  geom_point(size = 3.4) +
  geom_text_repel(
    aes(label = Cell_type), size = 2.8, show.legend = FALSE,
    min.segment.length = 0, box.padding = 0.3, max.overlaps = Inf
  ) +
  scale_colour_manual(values = celltype_colors) +
  labs(
    x = sprintf("PC1 (%.1f%%)", pca_var[1]),
    y = sprintf("PC2 (%.1f%%)", pca_var[2]),
    title = "D  Residual programme space"
  ) +
  theme_classic(base_size = 10) +
  theme(legend.position = "none")

ggsave(
  file.path(outdir, "residual_programme_space.pdf"),
  p_d, width = 5.5, height = 4.8, units = "in"
)