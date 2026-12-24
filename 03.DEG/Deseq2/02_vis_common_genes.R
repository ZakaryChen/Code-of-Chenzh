# =====================================================================
# Figure2：基于 fly/bee 共同基因 pseudobulk DESeq2 结果的单页可视化
#
# 合并参考：
#   Figure2.R
#   circular_barplot.R
#   celltype_log2FC_correlation.R
#
# 输入：
#   ~/SIBE/final_vision/03.DEG/Deseq2/
#     output_basic/All_celltypes_DESeq2_pseudobulk.txt
#
# 输出：
#   ~/SIBE/final_vision/03.DEG/Deseq2/vis/Figure_common_genes/
#   ~/SIBE/final_vision/03.DEG/Deseq2/vis/data_common_genes/
# =====================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggrepel)
  library(ggrastr)
  library(dplyr)
  library(data.table)
  library(tidyr)
  library(scales)
  library(patchwork)
  library(stringr)
  library(ggstats)
  library(pheatmap)
  library(UpSetR)
  library(plotrix)
  library(grid)
})

# =========================================================
# 1. 路径与参数
# =========================================================

root_dir <- path.expand("~/SIBE/final_vision/03.DEG/Deseq2/02_vis")
fig_dir  <- file.path(root_dir, "Figure_common_genes")
data_dir <- file.path(root_dir, "data_common_genes")
dir.create(fig_dir,  recursive = TRUE, showWarnings = FALSE)
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)

deg_dir <- path.expand("~/SIBE/final_vision/03.DEG/Deseq2/01_output_basic")
input_file <- file.path(deg_dir, "All_celltypes_DESeq2_pseudobulk.txt")
if (!file.exists(input_file)) {
  stop("找不到输入文件：", input_file)
}

padj_cutoff <- 0.05
lfc_cutoff  <- 1

all_deg <- fread(
  input_file,
  sep = "\t",
  header = TRUE,
  data.table = FALSE,
  check.names = FALSE
)

required_cols <- c(
  "Gene", "log2FoldChange", "padj", "Cell_type", "Comparison", "Label"
)
if (!all(required_cols %in% colnames(all_deg))) {
  stop("输入文件缺少列：", paste(setdiff(required_cols, colnames(all_deg)), collapse = ", "))
}

preferred_celltypes <- c(
  "Glia", "Kenyon", "Monoaminergic", "OPN", "fru","Cholinergic", "GABAergic")
observed_celltypes <- unique(as.character(all_deg$Cell_type))
celltypes <- preferred_celltypes[preferred_celltypes %in% observed_celltypes]
if (!setequal(celltypes, observed_celltypes)) {
  stop("存在未配置颜色的细胞类型：",
       paste(setdiff(observed_celltypes, celltypes), collapse = ", "))
}
n_celltype <- length(celltypes)

type_colors <- c(
  "Glia" = "#A8D5BA",
  "Kenyon" = "#9CC3E0",
  "Monoaminergic" = "#D73027",
  "OPN" = "#3789C3",
  "fru" = "#FF7F00",
  "Cholinergic" = "#AA2F46",
  "GABAergic" = "#F4DDA4")

type_colors <- type_colors[celltypes]

message("细胞类型（n = ", n_celltype, "）：", paste(celltypes, collapse = ", "))
message("输入 DEG 记录：", nrow(all_deg))

# =========================================================
# 2. DEG 数量统计柱状图
# =========================================================

deg_summary <- all_deg %>%
  dplyr::group_by(Cell_type) %>%
  dplyr::summarise(
    Up = sum(Label == "Up", na.rm = TRUE),
    Down = sum(Label == "Down", na.rm = TRUE),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    Total = Up + Down,
    Cell_type = factor(Cell_type, levels = Cell_type[order(Total)])
  )

write.csv(
  deg_summary,
  file.path(data_dir, "DEG_counts_per_celltype.csv"),
  row.names = FALSE
)

deg_long <- deg_summary %>%
  dplyr::select(Cell_type, Up, Down) %>%
  tidyr::pivot_longer(
    cols = c("Up", "Down"),
    names_to = "Direction",
    values_to = "N"
  ) %>%
  dplyr::mutate(
    Direction = factor(Direction, levels = c("Up", "Down")),
    N_signed = ifelse(Direction == "Up", N, -N)
  )

p_bar <- ggplot(deg_long, aes(x = Cell_type, y = N_signed, fill = Direction)) +
  geom_col(width = 0.7) +
  geom_hline(yintercept = 0, color = "grey20", linewidth = 0.3) +
  coord_flip() +
  scale_fill_manual(
    values = c("Up" = "#E8B28E", "Down" = "#A0BCB1"),
    labels = c("Up" = "Up (Honeybee)", "Down" = "Down (Drosophila)"),
    name = NULL
  ) +
  scale_y_continuous(
    labels = function(x) abs(x),
    breaks = scales::pretty_breaks()
  ) +
  labs(
    x = NULL,
    y = "Number of DEGs",
    title = "DEG counts per cell type (common-gene pseudobulk DESeq2)",
    subtitle = paste0("padj < ", padj_cutoff, " & |log2FC| > ", lfc_cutoff)
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = "top",
    plot.title = element_text(face = "bold")
  )

ggsave(
  file.path(fig_dir, "DEG_counts_barplot.pdf"),
  p_bar,
  width = 6.5,
  height = 5,
  device = "pdf"
)

# =========================================================
# 3. 全部 DEG 的 log2FC 分布
# =========================================================

# 抖动图横轴使用统一的细胞类型顺序，不按 DEG 数量排序
ct_levels <- celltypes

sig_deg <- all_deg %>%
  dplyr::filter(Label %in% c("Up", "Down"), is.finite(log2FoldChange)) %>%
  dplyr::mutate(
    Cell_type = factor(Cell_type, levels = ct_levels),
    Label = factor(Label, levels = c("Up", "Down"))
  )

count_df <- sig_deg %>%
  dplyr::group_by(Cell_type, Label) %>%
  dplyr::summarise(N = dplyr::n(), .groups = "drop")
print(count_df)

p_main <- ggplot(
  sig_deg,
  aes(x = Cell_type, y = log2FoldChange, colour = Cell_type)
) +
  geom_jitter(size = 0.4, width = 0.25, alpha = 0.7) +
  scale_colour_manual(values = type_colors) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  geom_hline(yintercept = lfc_cutoff, linetype = "dotted", color = "gray70") +
  geom_hline(yintercept = -lfc_cutoff, linetype = "dotted", color = "gray70") +
  facet_grid(
    Label ~ .,
    scales = "free_y",
    space = "free_y",
    labeller = labeller(
      Label = c(Up = "Up (Honeybee)", Down = "Down (Drosophila)")
    )
  ) +
  labs(
    title = "Honeybee vs Drosophila - Differential Expression Summary",
    y = expression(log[2] ~ "Fold Change"),
    x = NULL
  ) +
  theme_classic(base_size = 11) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.background = element_rect(fill = "grey92", color = NA),
    strip.text = element_text(face = "bold"),
    panel.grid.major.y = element_line(color = "grey90", linewidth = 0.2)
  )

ggsave(
  file.path(fig_dir, "Gplot_DEGs.pdf"),
  plot = p_main,
  width = 10,
  height = 9
)

# =========================================================
# 5. UpSet 图与花瓣图
# =========================================================

# 供 UpSet / 花瓣图使用的各细胞类型 DEG 基因列表
deg_list <- all_deg %>%
  dplyr::filter(
    !is.na(padj), padj < padj_cutoff,
    abs(log2FoldChange) > lfc_cutoff
  ) %>%
  dplyr::group_by(Cell_type) %>%
  dplyr::summarise(genes = list(unique(Gene)), .groups = "drop")
deg_list <- setNames(deg_list$genes, deg_list$Cell_type)
deg_list <- deg_list[celltypes]

# 七类共有的 DEG（花瓣图核心区使用）
common_genes <- Reduce(intersect, deg_list)

all_genes <- unique(unlist(deg_list))
deg_matrix <- sapply(deg_list, function(g) as.integer(all_genes %in% g))
rownames(deg_matrix) <- all_genes
mat_df <- as.data.frame(deg_matrix)

pdf(
  file.path(fig_dir, "DEG_upset.pdf"),
  height = 4.5,
  width = 6,
  onefile = FALSE
)
print(upset(
  mat_df,
  nsets = ncol(mat_df),
  nintersects = 50,
  matrix.color = "#FDC086",
  main.bar.color = "#73BAD6",
  sets.bar.color = unname(type_colors[colnames(mat_df)]),
  shade.color = "#F7A685",
  mb.ratio = c(0.6, 0.4),
  order.by = c("freq", "freq"),
  decreasing = c(TRUE, TRUE),
  show.numbers = "no",
  point.size = 1,
  line.size = 0.5
))
dev.off()

flower_plot <- function(sample, otu_num, core_otu, start, a, b, r,
                        ellipse_col, circle_col) {
  par(bty = "n", ann = FALSE, xaxt = "n", yaxt = "n", mar = c(1, 1, 1, 1))
  plot(c(0, 10), c(0, 10), type = "n")
  n <- length(sample)
  deg <- 360 / n

  lapply(seq_len(n), function(t) {
    draw.ellipse(
      x = 5 + cos((start + deg * (t - 1)) * pi / 180),
      y = 5 + sin((start + deg * (t - 1)) * pi / 180),
      col = ellipse_col[t],
      border = ellipse_col[t],
      a = a, b = b, angle = deg * (t - 1)
    )
    text(
      x = 5 + 2.5 * cos((start + deg * (t - 1)) * pi / 180),
      y = 5 + 2.5 * sin((start + deg * (t - 1)) * pi / 180),
      otu_num[t]
    )
    if (deg * (t - 1) < 180 && deg * (t - 1) > 0) {
      text(
        x = 5 + 3.3 * cos((start + deg * (t - 1)) * pi / 180),
        y = 5 + 3.3 * sin((start + deg * (t - 1)) * pi / 180),
        sample[t],
        srt = deg * (t - 1) - start,
        adj = 1,
        cex = 1
      )
    } else {
      text(
        x = 5 + 3.3 * cos((start + deg * (t - 1)) * pi / 180),
        y = 5 + 3.3 * sin((start + deg * (t - 1)) * pi / 180),
        sample[t],
        srt = deg * (t - 1) + start,
        adj = 0,
        cex = 1
      )
    }
  })

  draw.circle(x = 5, y = 5, r = r, col = circle_col, border = NA)
  text(x = 5, y = 5, paste("Core:", core_otu))
}

unique_genes <- lapply(names(deg_list), function(ct) {
  this <- deg_list[[ct]]
  others <- setdiff(names(deg_list), ct)
  setdiff(this, unique(unlist(deg_list[others])))
})
names(unique_genes) <- names(deg_list)

unique_summary <- data.frame(
  celltype = names(unique_genes),
  n_unique = sapply(unique_genes, length),
  stringsAsFactors = FALSE
) %>%
  dplyr::arrange(dplyr::desc(n_unique))

print(unique_summary)
write.table(
  unique_summary,
  file = file.path(data_dir, "DEG_unique_number_per_celltype.txt"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

pdf(file.path(fig_dir, "flower.pdf"), height = 6, width = 6)
flower_plot(
  sample = unique_summary$celltype,
  otu_num = unique_summary$n_unique,
  core_otu = length(common_genes),
  start = 90, a = 0.5, b = 2, r = 1,
  ellipse_col = unname(type_colors[unique_summary$celltype]),
  circle_col = "white"
)
dev.off()

# =========================================================
# 6. DEG shared / unique 瀑布图
# =========================================================

all_deg_w <- all_deg[!is.na(all_deg$pvalue), ]
all_deg_w$condition <- paste(all_deg_w$Cell_type, all_deg_w$Label, sep = "_")
all_deg_w$cluster <- all_deg_w$Cell_type

n_shared_show <- 60
n_unique_show <- 40
text.size <- 3

deg.group1 <- all_deg_w[str_detect(all_deg_w$condition, "_Up"), ]
deg.group2 <- all_deg_w[str_detect(all_deg_w$condition, "_Down"), ]
# 瀑布图横轴也使用统一的细胞类型顺序
ct_order_wf <- celltypes

make_waterfall <- function(deg_sub, group_name, fill_col,
                           n_shared_show = 60, n_unique_show = 40,
                           text.size = 3) {
  cluster_levels <- ct_order_wf
  tpos <- setNames(seq_along(cluster_levels), cluster_levels)

  gene_tab <- table(deg_sub$Gene)
  gene_sh <- names(gene_tab)[gene_tab >= 2]
  gene_uni <- names(gene_tab)[gene_tab < 2]

  sh_df <- deg_sub[deg_sub$Gene %in% gene_sh, c("Gene", "condition", "cluster")]
  freq <- as.data.frame(table(sh_df$Gene), stringsAsFactors = FALSE)
  colnames(freq) <- c("Gene", "freq")

  gene.order <- c()
  for (freqi in rev(unique(freq$freq))) {
    one <- freq[freq$freq == freqi, , drop = FALSE]
    if (nrow(one) > 1) {
      first_ct <- sapply(one$Gene, function(g) {
        min(tpos[sh_df$cluster[sh_df$Gene == g]])
      })
      one <- one[order(first_ct), , drop = FALSE]
    }
    gene.order <- c(gene.order, one$Gene)
  }

  gene_sh_show <- head(gene.order, n_shared_show)
  uni_df <- deg_sub[
    deg_sub$Gene %in% gene_uni,
    c("Gene", "condition", "cluster", "log2FoldChange")
  ]
  uni_df$cluster <- factor(uni_df$cluster, levels = cluster_levels)
  n_unique_each <- max(1, round(n_unique_show / length(cluster_levels)))
  gene_uni_show <- uni_df %>%
    dplyr::group_by(cluster) %>%
    dplyr::arrange(dplyr::desc(abs(log2FoldChange)), .by_group = TRUE) %>%
    dplyr::slice_head(n = n_unique_each) %>%
    dplyr::pull(Gene) %>%
    unique()

  plot.data <- deg_sub[
    deg_sub$Gene %in% c(gene_sh_show, gene_uni_show),
    c("Gene", "condition", "cluster")
  ]
  plot.data$Gene <- factor(plot.data$Gene, levels = rev(c(gene_sh_show, gene_uni_show)))
  plot.data$cluster <- factor(plot.data$cluster, levels = cluster_levels)

  p1 <- ggplot(plot.data, aes(x = cluster, y = Gene)) +
    geom_stripped_cols(odd = "#d9d9d9", even = "white", alpha = 0.5) +
    geom_tile(aes(width = 0.9), color = fill_col, fill = fill_col) +
    geom_hline(yintercept = length(gene_uni_show) + 0.5, linetype = 5) +
    scale_y_discrete(paste0(
      "shared: ", length(gene_sh), " genes (top ", n_shared_show,
      " shown); unique: ", length(gene_uni),
      " genes (top ", n_unique_show, " shown)"
    )) +
    scale_x_discrete(expand = c(0, 0)) +
    labs(
      title = paste0(group_name, " DEGs"),
      subtitle = paste0(
        "shown: top ", length(gene_sh_show), " shared + ",
        n_unique_each, "/celltype unique (of ",
        length(gene_sh) + length(gene_uni), " DEGs)"
      )
    ) +
    theme_bw() +
    theme(
      panel.grid = element_blank(),
      axis.ticks.y.left = element_blank(),
      axis.text.y.left = element_blank(),
      axis.title.y.left = element_text(size = 14),
      axis.text.x.bottom = element_text(angle = 45, hjust = 1, size = 12, color = "black"),
      axis.title.x.bottom = element_blank(),
      plot.title = element_text(size = 16, hjust = 0.5),
      plot.subtitle = element_text(size = 9, hjust = 0.5, color = "grey30")
    )

  txt_uni <- as.data.frame(table(factor(uni_df$cluster, levels = cluster_levels)))
  txt_sh <- as.data.frame(table(factor(sh_df$cluster, levels = cluster_levels)))

  p3 <- p1 +
    geom_label(
      data = txt_uni,
      mapping = aes(x = Var1, y = round(n_unique_show / 2), label = Freq),
      size = text.size, fill = "white", alpha = 0.85,
      linewidth = 0, label.padding = unit(0.06, "lines")
    ) +
    geom_label(
      data = txt_sh,
      mapping = aes(
        x = Var1,
        y = n_unique_show + round(n_shared_show / 2),
        label = Freq
      ),
      size = text.size, fill = "white", alpha = 0.85,
      linewidth = 0, label.padding = unit(0.06, "lines")
    )

  list(plot = p3, data = plot.data)
}

wf_up <- make_waterfall(
  deg.group1, "Up", "#EA6987",
  n_shared_show, n_unique_show, text.size
)
wf_down <- make_waterfall(
  deg.group2, "Down", "#6BAED6",
  n_shared_show, n_unique_show, text.size
)

p5 <- wf_up$plot + wf_down$plot
ggsave(p5, file = file.path(fig_dir, "瀑布图.pdf"), width = 7.5, height = 8)
write.csv(wf_up$data, file.path(data_dir, "瀑布图_up.csv"), row.names = FALSE)
write.csv(wf_down$data, file.path(data_dir, "瀑布图_down.csv"), row.names = FALSE)

# =========================================================
# 8. 全部细胞类型共有基因的 log2FC 热图
# =========================================================


target_genes <- c(
  "ROBO1", "FAS2", "MEF2", "FRU", "CASK",
  "CYFIP", "PAK3", "CAMKI", "CADPS", "RAB3-GAP",
  "KHC", "DDC", "VMAT", "RDL", "GABA-B-R1",
  "SEMA1B", "SEMA5C", "DSCAM3", "TKV", "ALK")

mat_lfc <- all_deg %>%
  dplyr::filter(Gene %in% target_genes) %>%
  dplyr::select(Gene, Cell_type, log2FoldChange) %>%
  tidyr::pivot_wider(names_from = Cell_type, values_from = log2FoldChange) %>%
  tibble::column_to_rownames("Gene") %>%
  as.matrix()

mat_lfc <- mat_lfc[
  intersect(target_genes, rownames(mat_lfc)),
  celltypes,
  drop = FALSE
]
mat_lfc <- mat_lfc[complete.cases(mat_lfc), , drop = FALSE]

if (nrow(mat_lfc) > 0) {
  lim <- max(abs(mat_lfc), na.rm = TRUE)

  group_colors <- c(
    "Glia" = "#A8D5BA",
    "Kenyon" = "#9CC3E0",
    "Neuron" = "#C9BCDD"
  )
  celltypes_in_mat <- colnames(mat_lfc)
  group_vec <- ifelse(
    celltypes_in_mat == "Glia", "Glia",
    ifelse(celltypes_in_mat == "Kenyon", "Kenyon", "Neuron")
  )

  annotation_col <- data.frame(
    Group = factor(group_vec, levels = names(group_colors)),
    Cell_type = factor(celltypes_in_mat, levels = names(type_colors)),
    row.names = celltypes_in_mat
  )

  ph <- pheatmap(
    mat_lfc,
    color = colorRampPalette(c("#4575B4", "white", "#D73027"))(100),
    breaks = seq(-lim, lim, length.out = 101),
    cluster_rows = TRUE,
    cluster_cols = TRUE,
    show_rownames = TRUE,
    show_colnames = TRUE,
    fontsize_row = 8,
    fontsize_col = 4,
    border_color = NA,
    main = paste0(
      "log2FC of genes shared by all ", n_celltype, " cell types"
    ),
    annotation_col = annotation_col,
    annotation_colors = list(
      Group = group_colors,
      Cell_type = type_colors
    ),
    angle_col = 45,
    silent = TRUE
  )

  heat_gt <- ph$gtable
  extra_w <- grid::unit(30, "bigpts")
  heat_gt$widths[3] <- heat_gt$widths[3] - extra_w
  heat_gt$widths[6] <- heat_gt$widths[6] + extra_w

  pdf(
    file.path(fig_dir, "DEG_common_log2FC_heatmap2.pdf"),
    width = 8,
    height = max(4.5, nrow(mat_lfc) * 0.15)
  )
  grid::grid.newpage()
  grid::grid.draw(heat_gt)
  dev.off()
}

# =========================================================
# 10. 各细胞类型火山图
# =========================================================

volcano_dir <- file.path(fig_dir, "volcano_plots")
dir.create(volcano_dir, recursive = TRUE, showWarnings = FALSE)

plot_volcano <- function(df, ct_name,
                         padj_cutoff = 0.05,
                         lfc_cutoff = 1,
                         label_top_n = 10) {
  df <- df %>%
    dplyr::mutate(
      neg_log10_padj = -log10(padj),
      neg_log10_padj = ifelse(
        is.infinite(neg_log10_padj),
        max(neg_log10_padj[is.finite(neg_log10_padj)]) + 5,
        neg_log10_padj
      ),
      Label = factor(Label, levels = c("Up", "Down", "Not"))
    )

  top_up <- df %>%
    dplyr::filter(Label == "Up") %>%
    dplyr::arrange(dplyr::desc(log2FoldChange)) %>%
    dplyr::slice_head(n = label_top_n)

  top_down <- df %>%
    dplyr::filter(Label == "Down") %>%
    dplyr::arrange(log2FoldChange) %>%
    dplyr::slice_head(n = label_top_n)

  label_df <- dplyr::bind_rows(top_up, top_down)
  n_up <- sum(df$Label == "Up", na.rm = TRUE)
  n_down <- sum(df$Label == "Down", na.rm = TRUE)

  ggplot(df, aes(x = log2FoldChange, y = neg_log10_padj)) +
    geom_point(aes(color = Label), size = 0.8, alpha = 0.7) +
    scale_color_manual(
      values = c("Up" = "#D7263D", "Down" = "#1B6CA8", "Not" = "grey75"),
      name = NULL
    ) +
    geom_vline(
      xintercept = c(-lfc_cutoff, lfc_cutoff),
      linetype = "dashed", color = "grey40", linewidth = 0.3
    ) +
    geom_hline(
      yintercept = -log10(padj_cutoff),
      linetype = "dashed", color = "grey40", linewidth = 0.3
    ) +
    geom_text_repel(
      data = label_df,
      aes(label = Gene),
      size = 2.2,
      max.overlaps = 30,
      box.padding = 0.3,
      segment.size = 0.2,
      min.segment.length = 0
    ) +
    labs(
      title = paste0(ct_name, "  (Up = ", n_up, ", Down = ", n_down, ")"),
      subtitle = "Honeybee vs Drosophila",
      x = expression(log[2] ~ "Fold Change (Honeybee / Drosophila)"),
      y = expression(-log[10] ~ "(padj)")
    ) +
    theme_bw(base_size = 11) +
    theme(
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold", size = 11),
      plot.subtitle = element_text(size = 9, color = "grey30")
    )
}

for (ct in celltypes) {
  df_ct <- all_deg %>% dplyr::filter(Cell_type == ct)
  if (nrow(df_ct) == 0) next

  p_volcano <- plot_volcano(df_ct, ct)
  ggsave(
    filename = file.path(volcano_dir, paste0("Volcano_", make.names(ct), ".pdf")),
    plot = p_volcano,
    width = 5,
    height = 4.5,
    device = "pdf"
  )
}

# =========================================================
# 10b. 六个非 Glia 细胞类型的四象限图（3 对）
# =========================================================

# 不画 Glia；剩余 6 类按生物学关系配成 3 对。
# 如果你更想按其他配对，只需要改这个列表。
quadrant_pairs <- list(
  c("Cholinergic", "GABAergic"),
  c("Kenyon", "OPN"),
  c("Monoaminergic", "fru")
)

quadrant_celltypes <- unlist(quadrant_pairs, use.names = FALSE)
if (!all(quadrant_celltypes %in% celltypes)) {
  stop(
    "四象限图需要的细胞类型不存在：",
    paste(setdiff(quadrant_celltypes, celltypes), collapse = ", ")
  )
}

quadrant_dir <- file.path(fig_dir, "quadrant_plots")
dir.create(quadrant_dir, recursive = TRUE, showWarnings = FALSE)

# 四象限方向都用火山图同一套阈值：|log2FC| > 1 且 padj < 0.05。
quad_lfc <- lfc_cutoff
quad_padj <- padj_cutoff

quad_colors <- c(
  Both_up = "#D7263D",
  Both_down = "#1B6CA8",
  A_up_B_down = "#7B3294",
  A_down_B_up = "#E08214",
  No_change = "grey78"
)

quadrant_data_all <- list()
quadrant_plots <- list()

for (pair in quadrant_pairs) {
  cell_a <- pair[1]
  cell_b <- pair[2]

  table_a <- all_deg %>%
    dplyr::filter(Cell_type == cell_a) %>%
    dplyr::select(
      Gene,
      log2FC_A = log2FoldChange,
      padj_A = padj
    )

  table_b <- all_deg %>%
    dplyr::filter(Cell_type == cell_b) %>%
    dplyr::select(
      Gene,
      log2FC_B = log2FoldChange,
      padj_B = padj
    )

  quad_data <- dplyr::inner_join(table_a, table_b, by = "Gene") %>%
    dplyr::filter(
      is.finite(log2FC_A),
      is.finite(log2FC_B)
    ) %>%
    dplyr::mutate(
      sig_A = !is.na(padj_A) & padj_A < quad_padj & abs(log2FC_A) > quad_lfc,
      sig_B = !is.na(padj_B) & padj_B < quad_padj & abs(log2FC_B) > quad_lfc,
      status = dplyr::case_when(
        sig_A & sig_B & log2FC_A > quad_lfc & log2FC_B > quad_lfc ~ "Both_up",
        sig_A & sig_B & log2FC_A < -quad_lfc & log2FC_B < -quad_lfc ~ "Both_down",
        sig_A & sig_B & log2FC_A > quad_lfc & log2FC_B < -quad_lfc ~ "A_up_B_down",
        sig_A & sig_B & log2FC_A < -quad_lfc & log2FC_B > quad_lfc ~ "A_down_B_up",
        TRUE ~ "No_change"
      )
    )

  # 四个彩色象限只保留两个细胞类型都显著的 co-DEG；其余为灰点。
  quad_data$status <- factor(quad_data$status, levels = names(quad_colors))

  quadrant_data_all[[paste(cell_a, cell_b, sep = "_vs_")]] <- quad_data

  quadrant_counts <- quad_data %>%
    dplyr::filter(status != "No_change") %>%
    dplyr::count(status, .drop = FALSE)
  count_value <- function(status_name) {
    hit <- quadrant_counts$n[quadrant_counts$status == status_name]
    if (length(hit) == 0L) 0L else as.integer(hit)
  }

  top_genes <- quad_data %>%
    dplyr::filter(status != "No_change") %>%
    dplyr::mutate(joint_score = sqrt(log2FC_A^2 + log2FC_B^2)) %>%
    dplyr::arrange(dplyr::desc(joint_score)) %>%
    dplyr::slice_head(n = 10) %>%
    dplyr::pull(Gene)

  axis_limit <- max(
    10,
    ceiling(max(abs(c(quad_data$log2FC_A, quad_data$log2FC_B)), na.rm = TRUE))
  )

  p_quadrant <- ggplot(
    quad_data,
    aes(x = log2FC_A, y = log2FC_B, colour = status)
  ) +
    geom_point(size = 1.7, alpha = 0.75) +
    scale_colour_manual(
      values = quad_colors,
      breaks = c("Both_up", "Both_down", "A_up_B_down", "A_down_B_up"),
      name = "Regulation status"
    ) +
    geom_vline(
      xintercept = c(-quad_lfc, quad_lfc),
      linetype = "dashed", linewidth = 0.4, colour = "grey35"
    ) +
    geom_hline(
      yintercept = c(-quad_lfc, quad_lfc),
      linetype = "dashed", linewidth = 0.4, colour = "grey35"
    ) +
    coord_cartesian(xlim = c(-axis_limit, axis_limit),
                    ylim = c(-axis_limit, axis_limit)) +
    labs(
      title = paste0(cell_a, " vs ", cell_b),
      subtitle = "Significant in both cell types | padj < 0.05, |log2FC| > 1",
      x = paste0("log2 Fold Change in ", cell_a),
      y = paste0("log2 Fold Change in ", cell_b)
    ) +
    theme_bw(base_size = 10) +
    theme(
      panel.grid = element_blank(),
      plot.title = element_text(face = "bold"),
      plot.subtitle = element_text(size = 8, colour = "grey30"),
      legend.position = "bottom"
    ) +
    geom_text_repel(
      data = dplyr::filter(quad_data, Gene %in% top_genes),
      aes(label = Gene),
      size = 2.4,
      max.overlaps = 20,
      box.padding = 0.35,
      segment.size = 0.2,
      min.segment.length = 0
    ) +
    annotate(
      "text", x = axis_limit * 0.96, y = axis_limit * 0.92,
      label = paste0("Both_up\n", count_value("Both_up")),
      hjust = 1, vjust = 1, size = 3
    ) +
    annotate(
      "text", x = -axis_limit * 0.96, y = axis_limit * 0.92,
      label = paste0("A_down_B_up\n", count_value("A_down_B_up")),
      hjust = 0, vjust = 1, size = 3
    ) +
    annotate(
      "text", x = axis_limit * 0.96, y = -axis_limit * 0.92,
      label = paste0("A_up_B_down\n", count_value("A_up_B_down")),
      hjust = 1, vjust = 0, size = 3
    ) +
    annotate(
      "text", x = -axis_limit * 0.96, y = -axis_limit * 0.92,
      label = paste0("Both_down\n", count_value("Both_down")),
      hjust = 0, vjust = 0, size = 3
    )

  plot_name <- paste0("Quadrant_", make.names(cell_a), "_vs_", make.names(cell_b))
  ggsave(
    file.path(quadrant_dir, paste0(plot_name, ".pdf")),
    p_quadrant,
    width = 6.5,
    height = 5.8
  )
  quadrant_plots[[plot_name]] <- p_quadrant
}

write.csv(
  dplyr::bind_rows(quadrant_data_all, .id = "pair"),
  file.path(data_dir, "Quadrant_6celltypes_3pairs.csv"),
  row.names = FALSE
)

combined_quadrant <- patchwork::wrap_plots(
  quadrant_plots,
  ncol = 3
)
ggsave(
  file.path(fig_dir, "Quadrant_6celltypes_3pairs.pdf"),
  combined_quadrant,
  width = 19,
  height = 6.2
)

# =========================================================
# 11. 细胞类型间 log2FC Pearson 相关热图
# =========================================================

deg_cor <- all_deg[
  all_deg$Cell_type %in% celltypes &
    is.finite(all_deg$log2FoldChange) &
    !is.na(all_deg$Gene),
  c("Gene", "Cell_type", "log2FoldChange")
]

deg_wide <- aggregate(
  log2FoldChange ~ Gene + Cell_type,
  data = deg_cor,
  FUN = mean
)
cor_input <- reshape(
  deg_wide,
  idvar = "Gene",
  timevar = "Cell_type",
  direction = "wide"
)
colnames(cor_input) <- sub("^log2FoldChange\\.", "", colnames(cor_input))
rownames(cor_input) <- cor_input$Gene
cor_input$Gene <- NULL
cor_input <- as.matrix(cor_input[, celltypes, drop = FALSE])

mat_complete <- cor_input[complete.cases(cor_input), , drop = FALSE]
if (nrow(mat_complete) < 10) {
  stop("共同检测基因太少，无法计算稳定的细胞类型间相关")
}

cor_mat <- cor(mat_complete, method = "pearson", use = "everything")

write.csv(
  data.frame(
    Cell_type = rownames(cor_mat),
    cor_mat,
    check.names = FALSE
  ),
  file.path(data_dir, "DEG_celltype_log2FC_correlation.csv"),
  row.names = FALSE
)

pair_idx <- which(upper.tri(cor_mat), arr.ind = TRUE)
pairs <- data.frame(
  Cell_type_1 = rownames(cor_mat)[pair_idx[, 1]],
  Cell_type_2 = colnames(cor_mat)[pair_idx[, 2]],
  Pearson_r = cor_mat[pair_idx],
  n_genes = nrow(mat_complete),
  stringsAsFactors = FALSE,
  check.names = FALSE
)
pairs <- pairs[order(pairs$Pearson_r), , drop = FALSE]
write.csv(
  pairs,
  file.path(data_dir, "DEG_celltype_log2FC_correlation_pairs.csv"),
  row.names = FALSE
)

min_pair <- pairs[1, , drop = FALSE]
max_pair <- pairs[nrow(pairs), , drop = FALSE]
glia_pairs <- pairs[
  pairs$Cell_type_1 == "Glia" | pairs$Cell_type_2 == "Glia",
  ,
  drop = FALSE
]

writeLines(
  c(
    "Cell-type log2FC Pearson correlation summary",
    paste0("Input: ", input_file),
    paste0(
      "Cell types (n = ", length(celltypes), "): ",
      paste(celltypes, collapse = ", ")
    ),
    paste0(
      "Genes used (complete cases across all ", length(celltypes),
      " cell types): ", nrow(mat_complete)
    ),
    paste0(
      "Off-diagonal correlation range: ",
      sprintf("%.4f", min(pairs$Pearson_r)), " to ",
      sprintf("%.4f", max(pairs$Pearson_r))
    ),
    paste0(
      "Mean off-diagonal correlation: ",
      sprintf("%.4f", mean(pairs$Pearson_r))
    ),
    paste0(
      "Lowest pair: ", min_pair$Cell_type_1, " vs ", min_pair$Cell_type_2,
      " (r = ", sprintf("%.4f", min_pair$Pearson_r), ")"
    ),
    paste0(
      "Highest pair: ", max_pair$Cell_type_1, " vs ", max_pair$Cell_type_2,
      " (r = ", sprintf("%.4f", max_pair$Pearson_r), ")"
    ),
    paste0(
      "Glia mean correlation with other cell types: ",
      sprintf("%.4f", mean(glia_pairs$Pearson_r))
    )
  ),
  file.path(data_dir, "DEG_celltype_log2FC_correlation_summary.txt")
)

annotation <- data.frame(
  Cell_type = factor(rownames(cor_mat), levels = celltypes),
  row.names = rownames(cor_mat)
)

cor_min <- floor(min(cor_mat[lower.tri(cor_mat)]) * 100) / 100
cor_breaks <- seq(cor_min, 1, length.out = 101)
cor_colors <- colorRampPalette(
  c("#F7FBFF", "#C6DBEF", "#6BAED6", "#2171B5")
)(100)

cor_heatmap_args <- list(
  mat = cor_mat,
  color = cor_colors,
  breaks = cor_breaks,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  clustering_method = "complete",
  clustering_distance_rows = as.dist(1 - cor_mat),
  clustering_distance_cols = as.dist(1 - cor_mat),
  display_numbers = TRUE,
  number_format = "%.2f",
  number_color = "black",
  fontsize = 10,
  fontsize_number = 9,
  border_color = "white",
  annotation_row = annotation,
  annotation_col = annotation,
  annotation_colors = list(Cell_type = type_colors),
  annotation_legend = FALSE,
  main = paste0(
    "Pearson correlation of log2FC across cell types\n",
    "Genes detected in all ", length(celltypes),
    " cell types (n = ", nrow(mat_complete), ")"
  ),
  angle_col = 45,
  silent = FALSE
)

pdf(
  file.path(fig_dir, "DEG_celltype_log2FC_correlation_heatmap.pdf"),
  width = 8.2,
  height = 7.2
)
do.call(pheatmap, cor_heatmap_args)
dev.off()

# =========================================================
# 12. 按共享细胞类型数排序的单环环形柱状图
# =========================================================

gene_stats <- function(df) {
  df %>%
    dplyr::group_by(Gene) %>%
    dplyr::summarise(
      n_cell = dplyr::n_distinct(Cell_type),
      mean_neglog10padj = mean(-log10(pmax(padj, .Machine$double.xmin))),
      mean_abs_log2FC = mean(abs(log2FoldChange)),
      .groups = "drop"
    )
}

pick_top_by_n <- function(df, ns = 2:n_celltype, top_n = 10) {
  st <- gene_stats(df)
  dplyr::bind_rows(lapply(ns, function(k) {
    st %>%
      dplyr::filter(n_cell == k) %>%
      dplyr::arrange(
        dplyr::desc(mean_neglog10padj),
        dplyr::desc(mean_abs_log2FC)
      ) %>%
      dplyr::slice_head(n = top_n) %>%
      dplyr::mutate(rank = dplyr::row_number()) %>%
      dplyr::select(
        n_cell, rank, Gene, mean_neglog10padj, mean_abs_log2FC
      )
  })) %>%
    dplyr::arrange(n_cell, rank) %>%
    dplyr::mutate(id = dplyr::row_number())
}

deg_up <- subset(all_deg, Label == "Up")
deg_down <- subset(all_deg, Label == "Down")

sel_up <- pick_top_by_n(deg_up)
sel_dn <- pick_top_by_n(deg_down)

write.csv(
  sel_up,
  file.path(data_dir, "top10_by_ncell_up.csv"),
  row.names = FALSE
)
write.csv(
  sel_dn,
  file.path(data_dir, "top10_by_ncell_down.csv"),
  row.names = FALSE
)

make_circle <- function(df, sel, title, plot_csv) {
  n <- nrow(sel)
  genes <- sel$Gene
  
  d <- df %>%
    dplyr::filter(Gene %in% genes) %>%
    dplyr::distinct(Gene, Cell_type) %>%
    dplyr::left_join(
      sel[, c("id", "n_cell", "rank", "Gene")],
      by = "Gene"
    ) %>%
    dplyr::arrange(id)
  
  stopifnot(
    all(
      table(d$id) ==
        sel$n_cell[match(names(table(d$id)), sel$id)]
    )
  )
  
  d$Cell_type <- factor(d$Cell_type, levels = rev(celltypes))
  
  # 基因名：y 跟随该基因所属组的柱高（n_cell）
  label_data <- sel %>%
    dplyr::mutate(
      angle = 90 - 360 * (id - 0.5) / n,
      hjust = ifelse(angle < -90, 1, 0),
      angle = ifelse(angle < -90, angle + 180, angle),
      y = n_cell + 0.35
    )
  
  y_upper <- n_celltype + 0.35 + 0.8
  
  p <- ggplot(d, aes(x = id, y = 1, fill = Cell_type)) +
    geom_col(width = 0.9, color = "white", linewidth = 0.18) +
    geom_text(
      data = label_data,
      aes(x = id, y = y, label = Gene, angle = angle, hjust = hjust),
      inherit.aes = FALSE,
      size = 2.6,
      color = "black",
      vjust = 0
    ) +
    scale_fill_manual(values = type_colors, drop = FALSE) +
    scale_x_continuous(limits = c(0, n + 1), expand = c(0, 0)) +
    ylim(c(-0.6, y_upper)) +
    coord_polar(theta = "x", start = 0, clip = "off") +
    guides(fill = guide_legend(reverse = TRUE, title = "Cell type")) +
    labs(title = title) +
    theme_void() +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 15),
      plot.margin = margin(8, 8, 8, 8),
      legend.position = "right",
      legend.title = element_text(size = 11),
      legend.text = element_text(size = 10),
      legend.key.size = unit(0.45, "cm")
    )
  
  write.csv(d, plot_csv, row.names = FALSE)
  invisible(p)
}

p_circular_up <- make_circle(
  deg_up, sel_up,
  title = paste0(
    "Up DEGs: top10 per shared-cell-type count, ordered 2 to ",
    n_celltype
  ),
  plot_csv = file.path(data_dir, "circular_barplot_up.csv")
)

ggsave(
  file.path(fig_dir, "circular_barplot_up.pdf"),
  p_circular_up,
  width = 12,
  height = 12,
  device = "pdf"
)

p_circular_down <- make_circle(
  deg_down, sel_dn,
  title = paste0(
    "Down DEGs: top10 per shared-cell-type count, ordered 2 to ",
    n_celltype
  ),
  plot_csv = file.path(data_dir, "circular_barplot_down.csv")
)

ggsave(
  file.path(fig_dir, "circular_barplot_down.pdf"),
  p_circular_down,
  width = 12,
  height = 12,
  device = "pdf"
)

message("\n全部图件完成：", fig_dir)
message("\n全部数据表完成：", data_dir)
