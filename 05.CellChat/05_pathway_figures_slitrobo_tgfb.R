# =====================================================================
# 指定通路的跨物种图：Slit-Robo 与 TGF-beta（04）
# ---------------------------------------------------------------------
# 输入：01 产出的 tables/shared7_communications.csv 与两个 *_shared7.rds
# 输出：figures/requested_slitrobo_tgfb/<通路名>/
#        A_LR_cellpair_bubble.pdf            LR × 细胞对 气泡图（按物种分面）
#        B_ligand_receptor_expression.pdf    配体/受体表达气泡图
#        C_directional_network_comparison.pdf 两物种方向性网络（同一色标与边宽，细胞类型标签在圈外）
#        cellchat_native/<slug>_D_<species>_chord.pdf      CellChat 原生弦图
#        cellchat_native/<slug>_E_<species>_gene_chord.pdf CellChat 基因层弦图
#       以及 A/B/C 对应的 _data.csv / _network_summary.csv
# 说明：本项目只保留 PDF，不输出 PNG，也不写 log 文件。
# =====================================================================

suppressPackageStartupMessages({
  library(CellChat)
  library(ggplot2)
  library(dplyr)
})

# ---------------------------------------------------------------------
# 1. 路径与参数
# ---------------------------------------------------------------------
root <- "/data/home/shimw/SIBE/final_vision/05.CellChat"
out_root <- file.path(root, "figures", "requested_slitrobo_tgfb")
dir.create(out_root, recursive = TRUE, showWarnings = FALSE)

# 只画这两个通路（课题需要）
pathways <- c(
  "Slit-Robo signaling pathway",
  "TGF beta signaling pathway"
)

# 只用 7 个共有细胞类型，保证蜜蜂和果蝇可以逐列对照
shared_types <- c(
  "Cholinergic", "fru", "GABAergic", "Glia",
  "Kenyon", "Monoaminergic", "OPN"
)
species_levels <- c("Honeybee", "Drosophila")

# 两个物种共用同一套细胞类型颜色，避免同色不同类
cell_colors <- CellChat::scPalette(length(shared_types))
names(cell_colors) <- shared_types

# ---------------------------------------------------------------------
# 2. 读输入
# ---------------------------------------------------------------------
comm <- read.csv(
  file.path(root, "tables", "shared7_communications.csv"),
  stringsAsFactors = FALSE,
  check.names = FALSE
)
comm$prob <- as.numeric(comm$prob)
comm$pval <- as.numeric(comm$pval)

objects <- list(
  Honeybee = readRDS(file.path(root, "objects", "cellchat_Honeybee_shared7.rds")),
  Drosophila = readRDS(file.path(root, "objects", "cellchat_Drosophila_shared7.rds"))
)

# ---------------------------------------------------------------------
# 3. 保存小工具
# ---------------------------------------------------------------------

# 通路名转成文件名安全的形式
slugify <- function(text) {
  text <- gsub("[^A-Za-z0-9]+", "_", as.character(text))
  gsub("^_+|_+$", "", text)
}

# 保存 ggplot 为 PDF
save_gg_pdf <- function(plot, path, width, height) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  ggsave(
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

# 保存 base R 绘图（netVisual_* 系列）为 PDF。
# 用 on.exit 保证无论画图是否报错都会关闭设备。
save_base_pdf <- function(path, width, height, draw_function) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  pdf(path, width = width, height = height)
  on.exit(dev.off(), add = TRUE)
  draw_function()
}

# ---------------------------------------------------------------------
# 画环形网络：细胞标签摆在圈外、自环朝外，参数与 02_visualize_CellChat.R 里的一致
# net_matrix       行/列都是细胞类型，值是要画的权重（这里是每 1,000 细胞的概率）
# vertex_sizes     命名的细胞数向量，用来决定节点大小
# vertex_colors    命名的颜色向量，节点和它发出的边共用同一个颜色
# title_text       面板标题
# subtitle_text    标题下面的一行小字（边数、总概率），可以为 NULL
# size_scale_max   两个物种共用的节点大小上限，保证左右两幅可比
# weight_scale_max 两个物种共用的边宽上限，保证左右两幅可比
# ---------------------------------------------------------------------
draw_circle_network <- function(net_matrix, vertex_sizes, vertex_colors,
                                title_text, subtitle_text = NULL,
                                size_scale_max = NULL,
                                weight_scale_max = NULL) {
  node_names <- rownames(net_matrix)
  n_nodes <- length(node_names)

  # 节点等距排在圆周上：从正右方开始逆时针
  angles <- seq(0, 2 * pi, length.out = n_nodes + 1)[seq_len(n_nodes)]
  coords <- cbind(cos(angles), sin(angles))

  graph <- igraph::graph_from_adjacency_matrix(
    net_matrix,
    mode = "directed",
    weighted = TRUE
  )

  # 边：颜色跟随发出信号的细胞类型，宽度按权重归一化
  edge_weights <- igraph::E(graph)$weight
  if (is.null(weight_scale_max)) {
    weight_scale_max <- max(edge_weights)
  }
  if (!is.finite(weight_scale_max) || weight_scale_max <= 0) {
    weight_scale_max <- 1
  }
  edge_ends <- igraph::ends(graph, es = igraph::E(graph), names = FALSE)
  edge_colors <- unname(vertex_colors[node_names][edge_ends[, 1]])
  igraph::E(graph)$color <- grDevices::adjustcolor(edge_colors, alpha.f = 0.5)
  igraph::E(graph)$width <- 0.3 + edge_weights / weight_scale_max * 6
  igraph::E(graph)$arrow.size <- 0.15
  igraph::E(graph)$arrow.width <- 0.8

  # 自环角度直接取节点本身的角度，圈就朝圆外长出去
  is_self_loop <- edge_ends[, 1] == edge_ends[, 2]
  igraph::E(graph)$loop.angle <- rep(0, length(edge_weights))
  if (any(is_self_loop)) {
    igraph::E(graph)$loop.angle[is_self_loop] <- angles[edge_ends[is_self_loop, 1]]
  }

  # 节点：大小按细胞数缩放；两个物种传同一个上限才可以直接比较
  node_sizes <- unname(vertex_sizes[node_names])
  node_sizes[is.na(node_sizes)] <- 0
  if (is.null(size_scale_max)) {
    size_scale_max <- max(node_sizes)
  }
  if (!is.finite(size_scale_max) || size_scale_max <= 0) {
    size_scale_max <- 1
  }
  igraph::V(graph)$size <- 6 + 12 * node_sizes / size_scale_max

  node_colors <- unname(vertex_colors[node_names])
  igraph::V(graph)$color <- node_colors
  igraph::V(graph)$frame.color <- node_colors

  # 画图：标签自己摆在圆外，视野留出外伸的自环和文字
  par(mar = c(0, 0, 3.8, 0))
  plot(
    graph,
    layout = coords,
    edge.curved = 0.15,
    vertex.label = NA,
    xlim = c(-1.80, 1.80),
    ylim = c(-1.80, 1.80),
    asp = 1
  )

  label_radius <- 1.50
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
    text(
      x = label_radius * cos(angles[i]),
      y = label_radius * sin(angles[i]),
      labels = node_names[i],
      cex = label_cex,
      adj = label_adj,
      col = "black",
      xpd = NA
    )
  }

  # 标题放在面板正上方，副标题（边数、总概率）紧跟其下
  mtext(title_text, side = 3, line = 1.7, cex = 1)
  if (!is.null(subtitle_text)) {
    mtext(subtitle_text, side = 3, line = 0.3, cex = 0.72)
  }
}

# ---------------------------------------------------------------------
# 4. 逐个通路出图
# ---------------------------------------------------------------------
for (pathway in pathways) {
  cat("绘制通路：", pathway, "\n", sep = "")

  slug <- slugify(pathway)
  out_dir <- file.path(out_root, slug)
  native_dir <- file.path(out_dir, "cellchat_native")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(native_dir, recursive = TRUE, showWarnings = FALSE)

  # 本通路的显著记录（p < 0.05 且概率 > 0）
  pathway_edges <- filter(comm, pathway_name == pathway, pval < 0.05, prob > 0)

  # -------------------------------------------------------------------
  # 图 A：LR × 细胞对气泡图（每个分面是一个 LR 对，物种写在分面标签里）
  # -------------------------------------------------------------------
  cat("  A：LR-细胞对气泡图\n")

  # 同一个 LR 在同一细胞对上可能有多条记录，取最大概率、最小 p 值
  edge_data <- pathway_edges |>
    group_by(species, interaction_name_2, source, target, ligand, receptor) |>
    summarise(
      prob = max(prob, na.rm = TRUE),
      pval = min(pval, na.rm = TRUE),
      .groups = "drop"
    )

  # p = 0 时用置换分辨率 1/1001 代替，避免 -log10(0) 无限大
  edge_data$significance <- -log10(pmax(edge_data$pval, 1 / 1001))
  edge_data$species <- factor(edge_data$species, levels = species_levels)
  edge_data$source <- factor(edge_data$source, levels = shared_types)
  edge_data$target <- factor(edge_data$target, levels = shared_types)

  # 分面顺序：先按物种，再按 LR 名称，保证每次跑出来顺序一致
  facet_order <- distinct(edge_data, species, interaction_name_2)
  facet_order$species_order <- match(as.character(facet_order$species), species_levels)
  facet_order <- arrange(facet_order, species_order, interaction_name_2)
  facet_levels <- paste0(
    facet_order$interaction_name_2, " (", facet_order$species, ")"
  )
  edge_data$facet_label <- paste0(
    edge_data$interaction_name_2, " (", edge_data$species, ")"
  )
  edge_data$facet_label <- factor(edge_data$facet_label, levels = facet_levels)

  # 分面多时用 5 列，少时最多 4 列，避免单图被拉得过宽
  n_facets <- nlevels(edge_data$facet_label)
  ncol <- min(4, n_facets)
  if (n_facets > 6) {
    ncol <- 5
  }
  plot_width <- max(10, 3.6 * ncol)
  plot_height <- max(7, 4.3 * ceiling(n_facets / ncol))

  write.csv(
    edge_data,
    file.path(out_dir, paste0(slug, "_A_LR_cellpair_data.csv")),
    row.names = FALSE
  )

  bubble_plot <- ggplot(
    edge_data,
    aes(x = source, y = target, size = prob, color = significance)
  ) +
    geom_point(alpha = 0.9) +
    facet_wrap(~facet_label, ncol = ncol, drop = TRUE) +
    scale_x_discrete(drop = FALSE) +
    scale_y_discrete(limits = rev(shared_types), drop = FALSE) +
    scale_size_continuous(
      trans = "log10",
      range = c(0.6, 7),
      name = "Communication\nprobability"
    ) +
    scale_color_gradientn(
      colours = c( "white", "#FF0000"), 
      limits = c(-log10(0.05), -log10(1 / 1001)),
      breaks = -log10(c(0.05,  1 / 1001)),
      labels = c("0.05", "0"),
      name = "Significance\n(p value)"
    ) +
    labs(
      title = paste0(pathway, ": significant LR-cell-pair communication"),
      subtitle = "Each facet is one LR pair; color is significance and size is communication probability",
      x = "Sender cell type",
      y = "Receiver cell type",
      caption = "p = 0 is displayed at the permutation resolution 1/1001."
    ) +
    theme_bw(base_size = 9) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      axis.text.y = element_text(size = 8),
      strip.text = element_text(size = 7),
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold")
    )

  save_gg_pdf(
    bubble_plot,
    file.path(out_dir, paste0(slug, "_A_LR_cellpair_bubble.pdf")),
    width = plot_width,
    height = plot_height
  )

  # -------------------------------------------------------------------
  # 图 B：配体/受体表达气泡图
  # 每一行是一个真实"发送 -> 接收"细胞对，左列看配体（发送细胞），右列看受体（接收细胞）
  # -------------------------------------------------------------------
  cat("  B：配体/受体表达气泡图\n")

  edges <- distinct(
    pathway_edges,
    species, interaction_name_2, source, target, ligand, receptor
  )

  # 逐物种从 signaling matrix 里取出基因在 7 个细胞群里的平均表达与表达比例
  expression_rows <- list()
  for (current_species in species_levels) {
    current_edges <- filter(edges, species == current_species)
    if (nrow(current_edges) == 0) {
      next
    }

    genes <- unique(c(current_edges$ligand, current_edges$receptor))
    expr_matrix <- objects[[current_species]]@data.signaling
    idents <- as.character(objects[[current_species]]@idents)
    gene_index <- match(toupper(genes), toupper(rownames(expr_matrix)))

    for (i in seq_along(genes)) {
      row_index <- gene_index[i]

      # 该基因不在表达矩阵里：全部记 0、present = FALSE，图上仍是 0
      if (is.na(row_index)) {
        expression_rows[[length(expression_rows) + 1]] <- data.frame(
          species = current_species,
          gene = genes[i],
          celltype = shared_types,
          mean_expression = 0,
          pct_expressing = 0,
          present = FALSE,
          stringsAsFactors = FALSE
        )
        next
      }

      values <- as.numeric(expr_matrix[row_index, ])
      mean_expression <- numeric(length(shared_types))
      pct_expressing <- numeric(length(shared_types))
      for (j in seq_along(shared_types)) {
        cell_values <- values[idents == shared_types[j]]
        mean_expression[j] <- mean(cell_values, na.rm = TRUE)
        pct_expressing[j] <- 100 * mean(cell_values > 0, na.rm = TRUE)
      }

      expression_rows[[length(expression_rows) + 1]] <- data.frame(
        species = current_species,
        gene = genes[i],
        celltype = shared_types,
        mean_expression = mean_expression,
        pct_expressing = pct_expressing,
        present = TRUE,
        stringsAsFactors = FALSE
      )
    }
  }
  expression_lookup <- bind_rows(expression_rows)

  # 配体在发送细胞里查，受体在接收细胞里查
  ligand_rows <- transmute(
    edges,
    species,
    interaction_name_2,
    source,
    target,
    measure = "Ligand in sender",
    gene = ligand
  )
  ligand_rows <- left_join(
    ligand_rows,
    expression_lookup,
    by = c("species", "gene", "source" = "celltype")
  )

  receptor_rows <- transmute(
    edges,
    species,
    interaction_name_2,
    source,
    target,
    measure = "Receptor in receiver",
    gene = receptor
  )
  receptor_rows <- left_join(
    receptor_rows,
    expression_lookup,
    by = c("species", "gene", "target" = "celltype")
  )

  expression_data <- bind_rows(ligand_rows, receptor_rows)
  expression_data$species <- factor(expression_data$species, levels = species_levels)
  expression_data$measure <- factor(
    expression_data$measure,
    levels = c("Ligand in sender", "Receptor in receiver")
  )
  expression_data$edge_id <- paste0(
    expression_data$source, " -> ", expression_data$target
  )
  expression_data$edge_id <- factor(
    expression_data$edge_id,
    levels = unique(expression_data$edge_id)
  )

  facet_order <- distinct(expression_data, species, interaction_name_2)
  facet_order$species_order <- match(as.character(facet_order$species), species_levels)
  facet_order <- arrange(facet_order, species_order, interaction_name_2)
  facet_levels <- paste0(
    facet_order$interaction_name_2, " (", facet_order$species, ")"
  )
  expression_data$facet_label <- paste0(
    expression_data$interaction_name_2, " (", expression_data$species, ")"
  )
  expression_data$facet_label <- factor(
    expression_data$facet_label,
    levels = facet_levels
  )

  n_facets <- nlevels(expression_data$facet_label)
  ncol <- min(4, n_facets)
  if (n_facets > 6) {
    ncol <- 5
  }
  plot_width <- max(12, 3.8 * ncol)
  plot_height <- 12
  if (n_facets <= 4) {
    plot_height <- 8
  } else if (n_facets <= 6) {
    plot_height <- 10
  }

  write.csv(
    expression_data,
    file.path(out_dir, paste0(slug, "_B_ligand_receptor_expression_data.csv")),
    row.names = FALSE
  )

  expression_plot <- ggplot(
    expression_data,
    aes(x = measure, y = edge_id, size = pct_expressing, color = mean_expression)
  ) +
    geom_point(alpha = 0.9) +
    facet_wrap(~facet_label, ncol = ncol, scales = "free_y", drop = TRUE,
               labeller = label_wrap_gen(width = 15)) +
    scale_size_continuous(
      range = c(0.5, 7),
      limits = c(0, 100),
      name = "% expressing"
    ) +
    scale_color_viridis_c(option = "C", name = "Mean\nexpression") +
    labs(
      title = paste0(pathway, ": ligand and receptor expression by communicating cell pair"),
      subtitle = "Ligand is measured in the sender; receptor is measured in the receiver",
      x = NULL,
      y = "Sender -> receiver",
      caption = "Size = percentage of cells with expression > 0; color = mean normalized expression."
    ) +
    theme_bw(base_size = 10) +
    theme(
      axis.text.x = element_text(angle = 25, hjust = 1),
      axis.text.y = element_text(size = 12),
      strip.text = element_text(size = 10, face = "bold", lineheight = 1.2), # 增加行高，让两行字不挤在一起
      strip.background = element_blank(),                  
      panel.spacing = unit(0.8, "lines"),                  
      panel.grid.minor = element_blank(),
      panel.border = element_rect(color = "grey80", fill = NA), 
      plot.title = element_text(face = "bold"),
      
      plot.margin = margin(t = 20, r = 15, b = 10, l = 15) 
    )
  
  if (pathway == "TGF beta signaling pathway") {
    p_width <- 20
    p_height <- 12
  } else if (pathway == "Slit-Robo signaling pathway") {
    p_width <- 20  
    p_height <- 9   
  } else {
    p_width <- 20   
    p_height <- 9
  }
  
  save_gg_pdf(
    expression_plot,
    file.path(out_dir, paste0(slug, "_B_ligand_receptor_expression.pdf")),
    width = p_width,
    height = p_height
  )
  
  # -------------------------------------------------------------------
  # 图 C：两物种方向性网络（同一套边宽与节点大小尺度，便于直接比较）
  # -------------------------------------------------------------------
  cat("  C：方向性网络对比\n")

  # 每个物种累加成 sender × receiver 的概率矩阵
  matrix_by_species <- list()
  counts_by_species <- list()
  for (current_species in species_levels) {
    species_edges <- filter(pathway_edges, species == current_species)
    one_matrix <- matrix(
      0,
      nrow = length(shared_types),
      ncol = length(shared_types),
      dimnames = list(shared_types, shared_types)
    )
    for (i in seq_len(nrow(species_edges))) {
      source_cell <- species_edges$source[i]
      target_cell <- species_edges$target[i]
      one_matrix[source_cell, target_cell] <- one_matrix[source_cell, target_cell] +
        species_edges$prob[i]
    }
    matrix_by_species[[current_species]] <- one_matrix
    counts_by_species[[current_species]] <- as.numeric(
      table(objects[[current_species]]@idents)[shared_types]
    )
  }

  # CellChat 概率受细胞数影响，统一换算成"每 1,000 个细胞"后再比较
  matrix_bee <- matrix_by_species[["Honeybee"]]
  matrix_fly <- matrix_by_species[["Drosophila"]]
  counts_bee <- counts_by_species[["Honeybee"]]
  counts_fly <- counts_by_species[["Drosophila"]]
  matrix_bee_per_1k <- matrix_bee / sum(counts_bee) * 1000
  matrix_fly_per_1k <- matrix_fly / sum(counts_fly) * 1000

  edge_max <- max(c(matrix_bee_per_1k, matrix_fly_per_1k), na.rm = TRUE)
  if (!is.finite(edge_max) || edge_max <= 0) {
    edge_max <- 1
  }
  vertex_max <- max(c(counts_bee, counts_fly), na.rm = TRUE)
  if (!is.finite(vertex_max) || vertex_max <= 0) {
    vertex_max <- 1
  }

  draw_network <- function() {
    # 两个物种并排；细胞类型标签已经摆在圈外，不需要再单独留一列图例
    par(mfrow = c(1, 2))

    draw_circle_network(
      net_matrix = matrix_bee_per_1k,
      vertex_sizes = stats::setNames(counts_bee, shared_types),
      vertex_colors = cell_colors,
      title_text = paste0("Honeybee | ", pathway),
      subtitle_text = paste0(
        "edges = ", sum(matrix_bee > 0),
        "; probability/1k cells = ", signif(sum(matrix_bee_per_1k), 3)
      ),
      size_scale_max = vertex_max,
      weight_scale_max = edge_max
    )

    draw_circle_network(
      net_matrix = matrix_fly_per_1k,
      vertex_sizes = stats::setNames(counts_fly, shared_types),
      vertex_colors = cell_colors,
      title_text = paste0("Drosophila | ", pathway),
      subtitle_text = paste0(
        "edges = ", sum(matrix_fly > 0),
        "; probability/1k cells = ", signif(sum(matrix_fly_per_1k), 3)
      ),
      size_scale_max = vertex_max,
      weight_scale_max = edge_max
    )
  }

  save_base_pdf(
    file.path(out_dir, paste0(slug, "_C_directional_network_comparison.pdf")),
    width = 14,
    height = 7.2,
    draw_function = draw_network
  )

  summary_data <- data.frame(
    pathway = pathway,
    species = species_levels,
    n_edges = c(sum(matrix_bee > 0), sum(matrix_fly > 0)),
    total_probability_raw = c(sum(matrix_bee), sum(matrix_fly)),
    total_probability_per_1k_cells = c(sum(matrix_bee_per_1k), sum(matrix_fly_per_1k)),
    n_cells = c(sum(counts_bee), sum(counts_fly)),
    stringsAsFactors = FALSE
  )
  write.csv(
    summary_data,
    file.path(out_dir, paste0(slug, "_C_network_summary.csv")),
    row.names = FALSE
  )

  # -------------------------------------------------------------------
  # 图 D/E：CellChat 原生弦图（按物种分开画）
  # -------------------------------------------------------------------
  for (species in species_levels) {
    cat("  D/E：", species, " 原生弦图\n", sep = "")
    object <- objects[[species]]
    short_pathway <- sub(" signaling pathway$", "", pathway)

    # D：细胞群层面的通路弦图
    draw_chord <- function() {
      netVisual_aggregate(
        object = object,
        signaling = pathway,
        signaling.name = paste(species, "|", short_pathway),
        layout = "chord",
        vertex.label.cex = 0.8
      )
    }
    save_base_pdf(
      file.path(native_dir, paste0(slug, "_D_", species, "_chord.pdf")),
      width = 8,
      height = 8,
      draw_function = draw_chord
    )

    # E：基因层面的配体-受体弦图
    draw_gene_chord <- function() {
      netVisual_chord_gene(
        object = object,
        signaling = pathway,
        lab.cex = 0.65,
        small.gap = 1,
        big.gap = 10,
        annotationTrackHeight = c(0.03),
        transparency = 0.4,
        title.name = paste(species, "|", pathway),
        legend.pos.x = 8,
        legend.pos.y = 8
      )
    }
    save_base_pdf(
      file.path(native_dir, paste0(slug, "_E_", species, "_gene_chord.pdf")),
      width = 10,
      height = 10,
      draw_function = draw_gene_chord
    )
  }
}

cat("04 通路图完成，输出目录：", out_root, "\n", sep = "")
