# =============================================================================
# 04_compare_visuals.R
# 跨物种对比图
#
# 保留：
#   02_differential_interaction_count_weight.pdf
#   04_rankNet_weight_annotated.pdf
#   09_signaling_role_{all,incoming,outgoing}_annotated.pdf
#   10_rankNet_weight_annotated_unstacked.pdf
#
# 删除：
#   01_interaction_totals_raw_normalized.pdf
#   03_cellpair_weight_ratio_heatmap.pdf
#   以及只服务这两张图的 comparison_interaction_totals.csv /
#   comparison_cellpair_metrics.csv 的写出
# =============================================================================

suppressPackageStartupMessages(library(CellChat))
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(patchwork))
suppressPackageStartupMessages(library(ComplexHeatmap))

# -----------------------------------------------------------------------------
# 1. 路径与参数
# -----------------------------------------------------------------------------
root       <- "/data/home/shimw/SIBE/final_vision/05.CellChat"
dir_obj    <- file.path(root, "objects")
dir_tab    <- file.path(root, "tables")
dir_fig    <- file.path(root, "figures", "comparison")
dir.create(dir_fig, showWarnings = FALSE, recursive = TRUE)

species_bee <- "Honeybee"
species_fly <- "Drosophila"

# 7 个共有细胞类型的固定显示顺序（与 01 脚本里的 shared_types 一致）
shared_types <- c("Cholinergic", "fru", "GABAergic", "Glia",
                  "Kenyon", "Monoaminergic", "OPN")

# 写 csv 的小工具：保证目录存在、行名不丢列
write_csv_safe <- function(df, filename) {
  write.csv(df, file.path(dir_tab, filename), row.names = FALSE)
}

# 保存 ggplot 为 pdf：统一的尺寸按需传入
save_ggplot_pdf <- function(plot, filename, width, height) {
  ggsave(filename = file.path(dir_fig, filename), plot = plot,
         width = width, height = height, device = "pdf")
}

# -----------------------------------------------------------------------------
# 2. 读入三个对象
# -----------------------------------------------------------------------------
cat("读入 CellChat 对象……\n")
chat_bee    <- readRDS(file.path(dir_obj, paste0("cellchat_", species_bee, "_shared7.rds")))
chat_fly    <- readRDS(file.path(dir_obj, paste0("cellchat_", species_fly, "_shared7.rds")))
chat_merged <- readRDS(file.path(dir_obj, "cellchat_merged_shared7.rds"))

# CellChat 对象的细胞数存在 idents 里（长度 = 细胞数）
n_cells_bee <- length(chat_bee@idents)
n_cells_fly <- length(chat_fly@idents)
cat("  蜜蜂细胞数：", n_cells_bee, "\n")
cat("  果蝇细胞数：", n_cells_fly, "\n")

# -----------------------------------------------------------------------------
# 3. 图 02：两物种的差异网络（红色=蜜蜂更强＝上调，蓝色=果蝇更强＝下调）
# -----------------------------------------------------------------------------
cat("画 02：差异相互作用网络……\n")

# 差异网络：net[[1]] - net[[2]]，即蜜蜂减果蝇（实验组减对照组）
# 差值为正 = 蜜蜂更强（上调）；差值为负 = 果蝇更强（下调）
diff_count  <- chat_merged@net[[1]][["count"]]  - chat_merged@net[[2]][["count"]]
diff_weight <- chat_merged@net[[1]][["weight"]] - chat_merged@net[[2]][["weight"]]

# 画一个差异网络。
# 说明：CellChat 自带的 netVisual_diffInteraction() 每次调用都会另起一页，
# 两张图放不进同一页，所以这里按它的规则自己画一遍：
#   边色  红=蜜蜂高（上调）、蓝=果蝇高（下调）；边宽 = 0.3 + |差值| / 最大差值 * 8
#   节点  等距排列在圆环上，颜色用 CellChat 的调色板
draw_diff_network <- function(net, title_text) {
  node_names <- rownames(net)
  n_nodes    <- length(node_names)
  
  # 节点位置：从正右方开始逆时针排一圈
  angles <- seq(0, 2 * pi, length.out = n_nodes + 1)[seq_len(n_nodes)]
  coords <- cbind(cos(angles), sin(angles))
  
  graph <- igraph::graph_from_adjacency_matrix(net, mode = "directed", weighted = TRUE)
  
  # 边：颜色表示方向，宽度按绝对值归一化
  edge_weights <- igraph::E(graph)$weight
  max_weight   <- max(abs(edge_weights))
  edge_colors  <- ifelse(edge_weights > 0, "#b2182b", "#2166ac")
  igraph::E(graph)$color <- grDevices::adjustcolor(edge_colors, alpha.f = 0.6)
  igraph::E(graph)$width <- 0.3 + abs(edge_weights) / max_weight * 8
  igraph::E(graph)$arrow.size  <- 0.2
  igraph::E(graph)$arrow.width <- 1
  
  # 自环朝圆外：自环角度直接取节点本身所在的角度，
  # 圈就会从节点沿着半径向外侧伸出去
  edge_ends <- igraph::ends(graph, es = igraph::E(graph), names = FALSE)
  is_self_loop <- edge_ends[, 1] == edge_ends[, 2]
  igraph::E(graph)$loop.angle <- rep(0, length(edge_weights))
  if (any(is_self_loop)) {
    igraph::E(graph)$loop.angle[is_self_loop] <- angles[edge_ends[is_self_loop, 1]]
  }
  
  # 节点：颜色沿用 CellChat 的调色板（与图 09 的列注释一致）
  node_colors <- utils::getFromNamespace("scPalette", "CellChat")(n_nodes)
  igraph::V(graph)$size  <- 18
  igraph::V(graph)$color <- node_colors
  igraph::V(graph)$frame.color <- node_colors
  
  # 画图：标签自己摆在圆外，位置可控
  par(mar = c(0, 0, 3, 0))
  plot(graph, layout = coords,
       edge.curved = 0.2,
       vertex.label = NA,
       xlim = c(-1.90, 1.90), ylim = c(-1.90, 1.90), asp = 1)
  
  label_radius <- 1.58
  for (i in seq_len(n_nodes)) {
    text(x = label_radius * cos(angles[i]),
         y = label_radius * sin(angles[i]),
         labels = node_names[i], cex = 0.85, xpd = NA)
  }
  
  # 标题放在面板正上方（图内顶部已经被外移的细胞标签占住）
  mtext(title_text, side = 3, line = 0.4, cex = 1.05)
}

pdf(file.path(dir_fig, "02_differential_interaction_count_weight.pdf"),
    width = 14, height = 7)
par(mfrow = c(1, 2))

draw_diff_network(diff_count,  "Differential interaction count (Honeybee - Drosophila)")
draw_diff_network(diff_weight, "Differential interaction strength (Honeybee - Drosophila)")

dev.off()

# -----------------------------------------------------------------------------
# 4. 有注释的通路（pathway_name 不是 "Other"），两个物种取并集
# -----------------------------------------------------------------------------
cat("确定有注释的通路集合……\n")

# 从两个对象各自的显著通讯里取通路名，去掉表示“无注释”的 Other
get_annotated_pathways <- function(chat) {
  comm <- subsetCommunication(chat)
  paths <- unique(comm$pathway_name)
  paths <- paths[!is.na(paths) & paths != "" & paths != "Other"]
  paths
}

annotated_pathways <- unique(c(get_annotated_pathways(chat_bee),
                               get_annotated_pathways(chat_fly)))
# 用不分大小写的字母序，保证 abelson 排在最前（与旧图一致）
annotated_pathways <- annotated_pathways[order(tolower(annotated_pathways))]
cat("  共", length(annotated_pathways), "条通路：", paste(annotated_pathways, collapse = " | "), "\n")

# 每个物种在每条通路上的记录数与权重（旧版 comparison_annotated_pathways.csv 的列）
# 说明：先列该物种有通讯记录的通路，再补上它没有记录的通路（计数为 0），与旧表一致
summarise_pathways <- function(chat, species_name, n_cells) {
  comm <- subsetCommunication(chat)
  comm$pathway_name[is.na(comm$pathway_name) | comm$pathway_name == ""] <- "Other"
  
  rows <- list()
  
  # 一、该物种确实有记录的通路（radix 排序 = C 语言字节序，与旧表的行序一致）
  present_pathways <- sort(unique(comm$pathway_name[comm$pathway_name != "Other"]),
                           method = "radix")
  for (i in seq_along(present_pathways)) {
    this_pathway <- present_pathways[i]
    hit <- comm$pathway_name == this_pathway
    rows[[length(rows) + 1]] <- data.frame(
      pathway_name = this_pathway,
      count        = sum(hit),
      weight       = sum(comm$prob[hit]),
      species      = species_name,
      n_cells      = n_cells,
      stringsAsFactors = FALSE
    )
  }
  
  # 二、该物种没有记录的通路，补 0 行
  missing_pathways <- sort(setdiff(annotated_pathways, present_pathways),
                           method = "radix")
  for (i in seq_along(missing_pathways)) {
    rows[[length(rows) + 1]] <- data.frame(
      pathway_name = missing_pathways[i],
      count        = 0,
      weight       = 0,
      species      = species_name,
      n_cells      = n_cells,
      stringsAsFactors = FALSE
    )
  }
  
  out <- do.call(rbind, rows)
  out$count_per_1k  <- out$count  / out$n_cells * 1000
  out$weight_per_1k <- out$weight / out$n_cells * 1000
  out[, c("pathway_name", "count", "weight", "species", "n_cells",
          "count_per_1k", "weight_per_1k")]
}

pathway_stats <- rbind(
  summarise_pathways(chat_bee, species_bee, n_cells_bee),
  summarise_pathways(chat_fly, species_fly, n_cells_fly)
)
write_csv_safe(pathway_stats, "comparison_annotated_pathways.csv")

# -----------------------------------------------------------------------------
# 5. 图 04 / 10：rankNet 信息流排名（堆叠 / 并排）
# -----------------------------------------------------------------------------
cat("画 04：rankNet 信息流排名（堆叠）……\n")

rank_stacked <- rankNet(chat_merged, mode = "comparison", comparison = 1:2,
                        measure = "weight", signaling = annotated_pathways,
                        stacked = TRUE, do.stat = TRUE, return.data = TRUE,
                        title = "Annotated-pathway information flow: weight (stacked)")
save_ggplot_pdf(rank_stacked$gg.obj, "04_rankNet_weight_annotated.pdf",
                width = 9, height = 6)
write_csv_safe(rank_stacked$signaling.contribution, "comparison_rankNet_weight.csv")

cat("画 10：rankNet 信息流排名（并排）……\n")

rank_unstacked <- rankNet(chat_merged, mode = "comparison", comparison = 1:2,
                          measure = "weight", signaling = annotated_pathways,
                          stacked = FALSE, do.stat = TRUE, return.data = TRUE,
                          title = "Annotated-pathway information flow: weight (side by side)")
save_ggplot_pdf(rank_unstacked$gg.obj, "10_rankNet_weight_annotated_unstacked.pdf",
                width = 10, height = 5)
write_csv_safe(rank_unstacked$signaling.contribution,
               "comparison_rankNet_weight_unstacked.csv")

# -----------------------------------------------------------------------------
# 6. 图 09：三个 pattern（all / incoming / outgoing）的信号角色热图，两物种并排
# -----------------------------------------------------------------------------
for (pattern_name in c("all", "incoming", "outgoing")) {
  cat("画 09：", pattern_name, " 信号角色热图……\n", sep = "")
  
  heatmap_bee <- netAnalysis_signalingRole_heatmap(
    chat_bee, signaling = annotated_pathways, pattern = pattern_name,
    title = species_bee, color.heatmap = "OrRd", width = 10, height = 8
  )
  heatmap_fly <- netAnalysis_signalingRole_heatmap(
    chat_fly, signaling = annotated_pathways, pattern = pattern_name,
    title = species_fly, color.heatmap = "OrRd", width = 10, height = 8
  )
  
  out_file <- file.path(dir_fig,
                        paste0("09_signaling_role_", pattern_name, "_annotated.pdf"))
  pdf(out_file, width = 13, height = 9)
  draw(heatmap_bee + heatmap_fly)
  dev.off()
}

# 记录每个 pattern 用了哪些通路，方便回查
manifest <- data.frame(
  pattern  = c("all", "incoming", "outgoing"),
  pathways = rep(paste(annotated_pathways, collapse = "; "), 3),
  stringsAsFactors = FALSE
)
write_csv_safe(manifest, "comparison_role_heatmap_manifest.csv")
cat("全部完成。图在：", dir_fig, "\n")