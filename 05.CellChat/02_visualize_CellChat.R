# =====================================================================
# CellChat 单物种种内图（02）
# ---------------------------------------------------------------------
# 本脚本只读 01 产出的完整对象，画每个物种各自的图，并写对应的表。
# 不涉及跨物种比较，也不生成 log 文件。
#
# 保留：
#   07  Top30 配体-受体对（species_dir/07_top30_ligand_receptor.pdf）
#   08  注释通路网络（species_dir/08_annotated_network_count_weight.pdf）
#   pathways/ 每条注释通路的 circle 与 chord
#
# 删除：
#   01 全局网络、03 信号角色散点、04 sender/receiver 归一化、10 逐 sender 气泡图
#   以及只服务于这些图的表格（sender/receiver normalized、sender_bubble 等）
#
# 环形网络画法：08 与 pathways/*_circle 不再调用 netVisual_circle，
# 统一用本脚本里的 draw_circle_network()，把细胞标签摆到圆外、自环朝外，
# 与 04_compare_visuals.R 里的差异网络保持一致。
# =====================================================================

suppressPackageStartupMessages({
  library(CellChat)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(forcats)
  library(scales)
})

# ---------------------------------------------------------------------
# 1. 路径与全局设置
# ---------------------------------------------------------------------
root <- "/data/home/shimw/SIBE/final_vision/05.CellChat"
dir_obj <- file.path(root, "objects")
dir_tab <- file.path(root, "tables")
dir_single <- file.path(root, "figures", "single_species")

dir.create(dir_tab, recursive = TRUE, showWarnings = FALSE)
dir.create(dir_single, recursive = TRUE, showWarnings = FALSE)

set.seed(1)

species_order <- c("Honeybee", "Drosophila")

# ---------------------------------------------------------------------
# 2. 读写与取数的小工具
# ---------------------------------------------------------------------

write_csv_safe <- function(data, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(data, path, row.names = FALSE, na = "")
}

save_gg_pdf <- function(plot, path, width, height) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(
    filename = path,
    plot = plot,
    width = width,
    height = height,
    units = "in",
    dpi = 300,
    bg = "white",
    limitsize = FALSE
  )
}

slugify <- function(text) {
  text <- gsub("[^A-Za-z0-9]+", "_", as.character(text))
  gsub("^_+|_+$", "", text)
}

communication_table <- function(object) {
  communication <- subsetCommunication(object, thresh = 0.05)
  no_name <- is.na(communication$pathway_name) | communication$pathway_name == ""
  communication$pathway_name[no_name] <- "Other"
  communication
}

cell_size_table <- function(object) {
  result <- as.data.frame(table(object@idents), stringsAsFactors = FALSE)
  colnames(result) <- c("celltype", "n_cells")
  result$celltype <- as.character(result$celltype)
  result
}

annotated_pathways <- function(object) {
  pathways <- object@netP$pathways
  pathways[!is.na(pathways) & pathways != "" & pathways != "Other"]
}

communication_matrix <- function(object, pathways, measure) {
  probability <- object@netP$prob[, , pathways, drop = FALSE]
  if (measure == "count") {
    return(apply(probability > 0, c(1, 2), sum))
  }
  apply(probability, c(1, 2), sum)
}

# 画一个环形网络：细胞标签摆在圈外、自环朝外。
# net_matrix   行/列都是细胞类型，值是要画的权重（计数或强度）
# vertex_sizes 命名的细胞数向量，用来决定节点大小
# vertex_colors 命名的颜色向量，节点与它发出的边共用同一个颜色
draw_circle_network <- function(net_matrix, vertex_sizes, vertex_colors, title_text) {
  node_names <- rownames(net_matrix)
  n_nodes <- length(node_names)

  # 节点等距排在圆周上：从正右方开始逆时针
  angles <- seq(0, 2 * pi, length.out = n_nodes + 1)[seq_len(n_nodes)]
  coords <- cbind(cos(angles), sin(angles))

  graph <- igraph::graph_from_adjacency_matrix(net_matrix, mode = "directed", weighted = TRUE)

  # 边：颜色跟随发出信号的细胞类型，宽度按权重归一化
  edge_weights <- igraph::E(graph)$weight
  max_weight <- max(edge_weights)
  edge_ends <- igraph::ends(graph, es = igraph::E(graph), names = FALSE)
  edge_colors <- unname(vertex_colors[node_names][edge_ends[, 1]])
  igraph::E(graph)$color <- grDevices::adjustcolor(edge_colors, alpha.f = 0.5)
  igraph::E(graph)$width <- 0.3 + edge_weights / max_weight * 6
  igraph::E(graph)$arrow.size <- 0.15
  igraph::E(graph)$arrow.width <- 0.8

  # 自环角度直接取节点本身的角度，圈就会朝圆外长出去
  is_self_loop <- edge_ends[, 1] == edge_ends[, 2]
  igraph::E(graph)$loop.angle <- rep(0, length(edge_weights))
  if (any(is_self_loop)) {
    igraph::E(graph)$loop.angle[is_self_loop] <- angles[edge_ends[is_self_loop, 1]]
  }

  # 节点：大小按细胞数缩放，颜色沿用 CellChat 的调色板
  node_sizes <- unname(vertex_sizes[node_names])
  node_sizes[is.na(node_sizes)] <- max(node_sizes, na.rm = TRUE)
  igraph::V(graph)$size <- 6 + 12 * node_sizes / max(node_sizes)

  node_colors <- unname(vertex_colors[node_names])
  igraph::V(graph)$color <- node_colors
  igraph::V(graph)$frame.color <- node_colors

  # 画图：标签自己摆在圆外，视野留出外伸的自环和标签
  par(mar = c(0, 0, 3, 0))
  plot(graph, layout = coords,
       edge.curved = 0.15,
       vertex.label = NA,
       xlim = c(-1.95, 1.95), ylim = c(-1.95, 1.95), asp = 1)

  label_radius <- 1.58
  label_cex <- if (n_nodes > 9) 0.7 else 0.85
  for (i in seq_len(n_nodes)) {
    # 圆周左右两侧的标签向外对齐，避免文字压到节点和自环上
    side <- cos(angles[i])
    label_adj <- if (side > 0.3) {
      c(0, 0.5)
    } else if (side < -0.3) {
      c(1, 0.5)
    } else {
      c(0.5, 0.5)
    }
    text(x = label_radius * cos(angles[i]),
         y = label_radius * sin(angles[i]),
         labels = node_names[i], cex = label_cex, adj = label_adj, xpd = NA)
  }

  # 标题放在面板正上方（图内顶部已经被外移的细胞标签占住）
  mtext(title_text, side = 3, line = 0.4, cex = 1)
}

# ---------------------------------------------------------------------
# 3. 逐个物种出图
# ---------------------------------------------------------------------

single_species_files <- c(
  Honeybee = file.path(dir_obj, "cellchat_Honeybee.rds"),
  Drosophila = file.path(dir_obj, "cellchat_Drosophila.rds")
)

manifest_rows <- list()

for (species in species_order) {
  cat("[", species, "] 读取对象\n", sep = "")
  object <- readRDS(single_species_files[[species]])

  species_dir <- file.path(dir_single, species)
  pathway_dir <- file.path(species_dir, "pathways")
  dir.create(species_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(pathway_dir, recursive = TRUE, showWarnings = FALSE)

  idents <- levels(object@idents)
  pathways <- annotated_pathways(object)

  # 细胞数表（后面画圆环网络时当节点大小用），按细胞类型命名，避免依赖行列顺序
  sizes <- cell_size_table(object)
  cell_sizes <- stats::setNames(sizes$n_cells, sizes$celltype)

  # 节点颜色：沿用 CellChat 默认调色板，按细胞类型命名
  palette_colors <- utils::getFromNamespace("scPalette", "CellChat")(length(idents))
  names(palette_colors) <- idents

  # -------------------------------------------------------------------
  # 图 7：Top30 配体-受体对（按最大通信概率排序）
  # -------------------------------------------------------------------
  cat("[", species, "] 07 Top30 LR\n", sep = "")
  communication <- communication_table(object)

  lr_data <- communication %>%
    group_by(interaction_name_2, pathway_name) %>%
    summarise(
      max_prob = max(prob, na.rm = TRUE),
      n_cell_pairs = n_distinct(paste(source, target)),
      .groups = "drop"
    ) %>%
    arrange(desc(max_prob)) %>%
    slice_head(n = 30)

  write_csv_safe(
    lr_data,
    file.path(dir_tab, paste0(species, "_top30_LR_summary.csv"))
  )

  top_lr_plot <- ggplot(
    lr_data,
    aes(
      x = max_prob,
      y = reorder(interaction_name_2, max_prob),
      size = n_cell_pairs,
      color = max_prob
    )
  ) +
    geom_point(alpha = 0.9) +
    scale_color_viridis_c(option = "C", name = "Maximum\nprobability") +
    scale_size_continuous(range = c(1, 7), name = "Cell pairs") +
    theme_classic(base_size = 9) +
    labs(
      x = "Maximum communication probability",
      y = NULL,
      title = paste0(species, ": top 30 ligand-receptor pairs")
    )

  save_gg_pdf(
    top_lr_plot,
    file.path(species_dir, "07_top30_ligand_receptor.pdf"),
    width = 11,
    height = 8
  )

  # -------------------------------------------------------------------
  # 图 8：注释通路网络（左数边、右强度）
  # -------------------------------------------------------------------
  cat("[", species, "] 08 注释通路网络\n", sep = "")

  annotated_count <- communication_matrix(object, pathways, "count")
  annotated_weight <- communication_matrix(object, pathways, "weight")

  pdf(file.path(species_dir, "08_annotated_network_count_weight.pdf"), width = 13, height = 7)
  par(mfrow = c(1, 2))
  draw_circle_network(
    annotated_count, cell_sizes, palette_colors,
    paste0(species, ": annotated LR count")
  )
  draw_circle_network(
    annotated_weight, cell_sizes, palette_colors,
    paste0(species, ": annotated communication weight")
  )
  dev.off()

  # -------------------------------------------------------------------
  # 附件：每条注释通路的 circle 与 chord 网络图
  # -------------------------------------------------------------------
  cat("[", species, "] 通路网络 circle/chord\n", sep = "")

  for (pathway in pathways) {
    pathway_slug <- slugify(pathway)

    for (layout in c("circle", "chord")) {
      out_file <- file.path(pathway_dir, paste0(pathway_slug, "_", layout, ".pdf"))
      dir.create(dirname(out_file), recursive = TRUE, showWarnings = FALSE)

      status <- "ok"
      message_text <- ""

      draw_ok <- tryCatch(
        {
          pdf(out_file, width = 8, height = 8)
          if (layout == "circle") {
            # circle 用本脚本自己的画法：标签在圈外、自环朝外
            pathway_prob <- object@netP$prob[, , pathway, drop = FALSE]
            pathway_matrix <- apply(pathway_prob, c(1, 2), sum)
            draw_circle_network(
              pathway_matrix, cell_sizes, palette_colors,
              paste0(species, ": ", pathway)
            )
          } else {
            # chord 仍用 CellChat 自带的弦图
            netVisual_aggregate(
              object,
              signaling = pathway,
              layout = layout,
              vertex.label.cex = 0.75,
              signaling.name = paste0(species, ": ", pathway)
            )
          }
          dev.off()
          TRUE
        },
        error = function(e) {
          while (grDevices::dev.cur() > 1) {
            grDevices::dev.off()
          }
          status <<- "failed"
          message_text <<- conditionMessage(e)
          FALSE
        }
      )

      if (!draw_ok) {
        pdf(out_file, width = 8, height = 8)
        plot.new()
        title(main = paste0(pathway, " ", layout, " unavailable"))
        text(0.5, 0.5, message_text, cex = 0.8)
        dev.off()
      }

      manifest_rows[[length(manifest_rows) + 1]] <- data.frame(
        species = species,
        pathway_name = pathway,
        figure_type = layout,
        file = sub(paste0(root, "/"), "", out_file, fixed = TRUE),
        status = status,
        message = message_text,
        stringsAsFactors = FALSE
      )
    }
  }
}

# ---------------------------------------------------------------------
# 4. 汇总单物种侧产生的表
# ---------------------------------------------------------------------
manifest_all <- bind_rows(manifest_rows)
write_csv_safe(manifest_all, file.path(dir_tab, "single_species_followup_figure_manifest.csv"))

cat("02 单物种图完成\n")
