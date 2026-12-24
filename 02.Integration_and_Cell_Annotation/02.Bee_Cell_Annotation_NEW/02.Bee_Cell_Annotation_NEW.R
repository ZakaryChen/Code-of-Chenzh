# =====================================================================
# 02.Bee_Cell_Annotation_NEW / code_readable — 合并代码页
# ---------------------------------------------------------------------
# 把原来 00–06 七个脚本按依赖顺序合并在一页，分节排列：
#   00 配置 → 01 工具函数 → 02 果蝇注释 → 03 蜜蜂注释
#   → 04 蜜蜂子集 → 05 汇总图表 → 06 子集概览
#
# 没有 source 调用、没有 run-all 包装，也没有串联入口：每一节都是普通代码，
# 按顺序阅读；执行时逐节运行，后一节依赖前一节在当前 R 会话中生成的对象。
# 所有输入输出路径已指向 final_vision。
# =====================================================================

# =====================================================================
# 00. 配置：路径、输入文件、分组顺序、配色与标记基因
# 原 00_config.R
# ---------------------------------------------------------------------
# 本节集中定义路径、输入文件、分组顺序、配色和标记基因。
# 本节只做定义，不读取数据，也不执行注释或绘图。
# =====================================================================


# ---------------------------------------------------------------------
# 目录
# ---------------------------------------------------------------------
PROJECT_ROOT <- "/data/home/shimw/SIBE"
BASE_DIR <- file.path(
  PROJECT_ROOT,
  "final_vision",
  "02.Integration_and_Cell_Annotation"
)
NEW_DIR <- file.path(BASE_DIR, "02.Bee_Cell_Annotation_NEW")
CODE_DIR <- file.path(NEW_DIR, "code_readable")

CONVERT_DIR <- file.path(BASE_DIR, "01.Convert")
OLD_BEE_DIR <- file.path(BASE_DIR, "02.Bee_Cell_Annotation")

RESULT_DIR <- file.path(NEW_DIR, "results")
RDS_DIR <- file.path(RESULT_DIR, "rds")
TABLE_DIR <- file.path(RESULT_DIR, "tables")
FIG_DIR <- file.path(RESULT_DIR, "figures")

for (output_dir in c(RESULT_DIR, RDS_DIR, TABLE_DIR, FIG_DIR)) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
}


# ---------------------------------------------------------------------
# 输入与输出文件
# ---------------------------------------------------------------------
# 转换后的对象只保留表达矩阵，是注释流程的主输入。
BEE_CONVERTED <- file.path(CONVERT_DIR, "seudt_bee.rds")
FLY_CONVERTED <- file.path(CONVERT_DIR, "seudt_fly.rds")

# 作者对象提供原始标签和已经计算好的降维坐标。
BEE_ORIGINAL <- file.path(
  PROJECT_ROOT,
  "final_vision",
  "01.orig",
  "Apis_mellifera_honeybee",
  "Apis_mellifera_honeybee.rds"
)
FLY_ORIGINAL <- file.path(
  PROJECT_ROOT,
  "final_vision",
  "01.orig",
  "Drosophila_fly",
  "Comparative_fly.rds"
)

# 蜜蜂聚类结构沿用旧版结果，避免重新聚类后与既有注释错位。
BEE_SUB_CLUSTERS <- file.path(
  OLD_BEE_DIR,
  "seudt_bee_sub_hierarchical.rds"
)
BEE_CLUSTER_MARKERS <- file.path(
  OLD_BEE_DIR,
  "bee_cluster_markers.rds"
)
BEE_V1_ANNOTATED <- file.path(
  OLD_BEE_DIR,
  "seudt_bee_major_annotated.rds"
)

# 后续脚本共用的对象路径统一放在这里，避免各脚本重复拼接目录。
FLY_ANNOTATED_RDS <- file.path(RDS_DIR, "seudt_fly_annotated_v2.rds")
BEE_ANNOTATED_RDS <- file.path(RDS_DIR, "seudt_bee_annotated_v2.rds")
BEE_CENTRAL_RDS <- file.path(RDS_DIR, "seudt_bee_central_brain_like_v2.rds")
BEE_NONOPTIC_RDS <- file.path(RDS_DIR, "seudt_bee_nonoptic_v2.rds")
BEE_MAIN_RDS <- file.path(RDS_DIR, "seudt_bee_main_comparison_v2.rds")
BEE_NONOPTIC_MAIN_RDS <- file.path(RDS_DIR, "seudt_bee_nonoptic_main_v2.rds")

required_inputs <- c(
  BEE_CONVERTED,
  FLY_CONVERTED,
  BEE_ORIGINAL,
  FLY_ORIGINAL,
  BEE_SUB_CLUSTERS,
  BEE_CLUSTER_MARKERS,
  BEE_V1_ANNOTATED
)

missing_inputs <- required_inputs[!file.exists(required_inputs)]
if (length(missing_inputs) > 0) {
  stop(
    "Missing input files:\n",
    paste(missing_inputs, collapse = "\n")
  )
}


# ---------------------------------------------------------------------
# 运行选项
# ---------------------------------------------------------------------
set.seed(123)
options(stringsAsFactors = FALSE)

# Seurat 的多线程任务会预估全局变量大小，这里沿用原流程的上限。
options(future.globals.maxSize = 50000 * 1024^2)


# ---------------------------------------------------------------------
# 分组顺序与配色
# ---------------------------------------------------------------------
# 因子水平同时决定图例顺序和表格排序，因此显式固定。
GROUP_LEVELS <- c(
  "Glia",
  "Kenyon",
  "Monoaminergic",
  "OPN",
  "fru",
  "Cholinergic",
  "GABAergic",
  "Clock",
  "Poxn",
  "Neuropeptidergic",
  "Glutamatergic",
  "Mixed_neurotransmitter",
  "Unresolved"
)

GROUP_COLORS <- c(
  "Glia" = "#A8D5BA",
  "Kenyon" = "#9CC3E0",
  "Monoaminergic" = "#D73027",
  "OPN" = "#3789C3",
  "fru" = "#FF7F00",
  "Cholinergic" = "#AA2F46",
  "GABAergic" = "#F4DDA4",
  "Clock" = "#984EA3",
  "Poxn" = "#F781BF",
  "Neuropeptidergic" = "#FFD92F",
  "Glutamatergic" = "#E78663",
  "Mixed_neurotransmitter" = "#999999",
  "Unresolved" = "#D9D9D9"
)


# ---------------------------------------------------------------------
# 作者标签清单
# ---------------------------------------------------------------------
# 标签必须与作者对象中的原字符串完全一致。
BEE_KC_LABELS <- c(
  "Kenyon cells",
  "non-compact Kenyon cells",
  "inner-compact Kenyon cells"
)

BEE_GLIA_LABELS <- c(
  "astrocyte-like glia",
  "cortex glia",
  "perineurial glia",
  "subperineurial glia",
  "unannotated sws-expressing"
)

BEE_OPTIC_LABELS <- c(
  "unannotated optic lobe",
  "T1 neurons",
  "T4/T5 neurons",
  "Mi1 neurons",
  "C2/C3 neurons"
)

BEE_RETINA_LABELS <- c("retinal cells")
BEE_OPN_LABELS <- c("adPNs", "lPNs")

FLY_NP_LABELS <- c(
  "sNPF",
  "CCHa2",
  "Mip",
  "Dh31",
  "Tk",
  "sNPF_CCHa2_AstC",
  "NPF_Dh31",
  "NPF_AstA",
  "RYa",
  "AstC_FMRFa",
  "Tk_Mip_RYa",
  "FMRFa_Dh44",
  "MS",
  "Tk_sNPF",
  "sNPF_Dh44",
  "FMRFa"
)

FLY_GLIA_LABELS <- c("CTX", "ENS", "AST", "PRN", "SUB")
FLY_KC_LABELS <- c("γ-KC", "αβ-KC", "α'β'-KC")
FLY_MA_LABELS <- c("DOP", "SER", "DOP/SER", "OCTY", "Tbh", "TY")


# ---------------------------------------------------------------------
# 蜜蜂聚类判定使用的标记基因
# ---------------------------------------------------------------------
MARKER_SETS <- list(
  MA = c("VMAT", "TRHN", "TDC2", "DATI"),
  OPN = c("ACJ6", "OTP"),
  fru = c("FRU", "BRU3", "TEI", "CA-ALPHA1T", "CG2269", "JEB"),
  Clock = c("CYC"),
  Poxn = c("POXN"),
  NP = c("AST", "SIF", "ITP", "NPF", "EH"),
  ACh = c("CHAT", "VACHT"),
  Glu = c("VGLUT"),
  GABA = c("GAD1", "VGAT")
)

# =====================================================================
# 01. 工具函数：降维搬运、分组计数、基因匹配、气泡图
# 原 01_utils.R
# ---------------------------------------------------------------------
# 本节只保留多个分析步骤确实会共用的逻辑：
#   1. 搬运作者降维结果；
#   2. 汇总分组细胞数；
#   3. 大小写不敏感地匹配标记基因；
#   4. 绘制统一风格的标记基因气泡图。
#
# 只在某一个步骤使用的规则留在对应小节中，避免这一节成为大杂烩。
# =====================================================================


# ---------------------------------------------------------------------
# 搬运作者对象中已经算好的降维坐标
# ---------------------------------------------------------------------
add_author_reductions <- function(
    obj,
    ref,
    reductions = c("pca", "umap", "tsne")
) {
  # 细胞名集合必须完全一致，否则按名称取坐标可能静默错位。
  if (!setequal(colnames(obj), colnames(ref))) {
    stop("Cell names differ between the converted object and the author object.")
  }

  for (reduction_name in reductions) {
    if (!reduction_name %in% Reductions(ref)) {
      next
    }

    embeddings <- Embeddings(ref, reduction = reduction_name)[
      colnames(obj),
      ,
      drop = FALSE
    ]

    reduction_key <- paste0("author", toupper(reduction_name), "_")

    obj[[paste0("author_", reduction_name)]] <- CreateDimReducObject(
      embeddings = embeddings,
      key = reduction_key,
      assay = DefaultAssay(obj)
    )
  }

  obj
}


# ---------------------------------------------------------------------
# 汇总分组细胞数与占比
# ---------------------------------------------------------------------
summarise_group_counts <- function(
    obj,
    group_col = "comparison_group"
) {
  obj@meta.data %>%
    count(.data[[group_col]], name = "n") %>%
    mutate(percent = round(100 * n / sum(n), 2)) %>%
    arrange(desc(n))
}


# ---------------------------------------------------------------------
# 按大小写不敏感的方式匹配标记基因
# ---------------------------------------------------------------------
# 返回对象中实际存在的原始基因名，以便后续绘图使用。
match_genes_case_insensitive <- function(genes, available_genes) {
  matched_index <- match(toupper(genes), toupper(available_genes))
  available_genes[matched_index[!is.na(matched_index)]]
}


# ---------------------------------------------------------------------
# 绘制统一风格的标记基因气泡图
# ---------------------------------------------------------------------
# 果蝇和蜜蜂使用同一套坐标轴、点大小范围和颜色渐变。
make_marker_dotplot <- function(
    obj,
    marker_sets,
    group_col,
    group_levels
) {
  available_genes <- rownames(obj[["RNA"]])

  matched_marker_sets <- lapply(
    marker_sets,
    match_genes_case_insensitive,
    available_genes = available_genes
  )
  matched_marker_sets <- matched_marker_sets[
    lengths(matched_marker_sets) > 0
  ]

  feature_genes <- unique(
    unlist(matched_marker_sets, use.names = FALSE)
  )

  # 只保留要展示的分组：把不在这份标记基因清单里的群（如 Unresolved、
  # Mixed_neurotransmitter）留在因子外会产生 NA 分组，DotPlot 组装行时
  # 会因此得到空 data.frame 并报错，所以先按细胞子集，再按实际存在的水平定序。
  group_values <- as.character(obj@meta.data[[group_col]])
  plotted_levels <- intersect(group_levels, unique(group_values))
  if (length(plotted_levels) == 0) {
    stop("None of the requested groups are present in column: ", group_col)
  }
  obj <- subset(obj, cells = colnames(obj)[group_values %in% plotted_levels])
  obj@meta.data[[group_col]] <- factor(
    as.character(obj@meta.data[[group_col]]),
    levels = plotted_levels
  )

  dotplot <- DotPlot(
    obj,
    features = feature_genes,
    assay = "RNA",
    group.by = group_col
  ) +
    RotatedAxis() +
    scale_x_discrete("") +
    scale_y_discrete("") +
    scale_size_continuous(range = c(1, 15)) +
    scale_color_gradientn(
      colors = rev(RColorBrewer::brewer.pal(n = 11, name = "RdYlBu")),
      name = "Average Expression"
    )

  dotplot
}

# =====================================================================
# 02. 果蝇注释：粗分组、脑区与置信度、作者 UMAP/tSNE
# 原 02_annotate_fly.R
# ---------------------------------------------------------------------
# 果蝇注释步骤：
#   1. 将作者细分标签收成跨物种可比较的粗分组；
#   2. 补充脑区、置信度和筛选标记；
#   3. 搬运作者已经计算好的 UMAP 和 tSNE；
#   4. 保存一步注释结果、统计表、降维图和标记基因气泡图。
# =====================================================================

if (!exists("FLY_CONVERTED")) {
  stop("请先执行本文件第 00 节（配置）")
}
if (!exists("add_author_reductions")) {
  stop("请先执行本文件第 01 节（工具函数）")
}

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tibble)
  library(ggplot2)
})


# ---------------------------------------------------------------------
# 作者标签映射规则
# ---------------------------------------------------------------------
# 大多数果蝇标签可以直接作为粗分组，只有神经肽亚型需要合并。
collapse_fly_author <- function(labels) {
  author_label <- as.character(labels)

  major_map <- c(
    setNames(rep("Kenyon", length(FLY_KC_LABELS)), FLY_KC_LABELS),
    setNames(rep("Glia", length(FLY_GLIA_LABELS)), FLY_GLIA_LABELS),
    setNames(rep("Monoaminergic", length(FLY_MA_LABELS)), FLY_MA_LABELS),
    "Ach" = "Cholinergic",
    "Glu" = "Glutamatergic",
    "GABA" = "GABAergic",
    "OPN" = "OPN",
    "Poxn" = "Poxn",
    "fru" = "fru",
    "Clock" = "Clock",
    setNames(
      rep("Neuropeptidergic", length(FLY_NP_LABELS)),
      FLY_NP_LABELS
    )
  )

  comparison_group <- unname(major_map[author_label])
  comparison_group[is.na(comparison_group)] <- "Unresolved"

  tibble(
    author_label = author_label,
    author_major_group = comparison_group,
    cell_identity = author_label,
    comparison_group = comparison_group,
    brain_region = "central_brain_like",
    region_confidence = "high",
    region_source = "fly_object_central_brain"
  )
}


# ---------------------------------------------------------------------
# 1. 读取转换后的果蝇对象
# ---------------------------------------------------------------------
cat("[fly] reading converted object\n")
fly <- readRDS(FLY_CONVERTED)
DefaultAssay(fly) <- "RNA"


# ---------------------------------------------------------------------
# 2. 补充作者标签、粗分组和筛选列
# ---------------------------------------------------------------------
cat("[fly] step 1: author label -> coarse major group\n")
fly_meta <- collapse_fly_author(fly$fly_annotation)
fly@meta.data <- cbind(fly@meta.data, fly_meta)

fly$author_major_group <- factor(
  fly$author_major_group,
  levels = GROUP_LEVELS
)
fly$comparison_group <- factor(
  fly$comparison_group,
  levels = GROUP_LEVELS
)

fly$brain_region <- factor(
  fly$brain_region,
  levels = c("central_brain_like", "optic_lobe", "retina", "unknown")
)
fly$region_confidence <- factor(
  fly$region_confidence,
  levels = c("high", "medium", "low", "unknown")
)

# 果蝇对象本身只包含中央脑。
fly$include_central_brain_like <- TRUE
fly$include_main_comparison <- fly$comparison_group != "Unresolved"

fly$annotation_source <- "fly_author_label_v2"
fly$annotation_confidence <- ifelse(
  fly$comparison_group == "Unresolved",
  "Unresolved",
  "High"
)


# ---------------------------------------------------------------------
# 3. 搬运作者降维与 active ident
# ---------------------------------------------------------------------
cat("[fly] attaching author UMAP/tSNE from Comparative_fly.rds\n")
fly_orig <- readRDS(FLY_ORIGINAL)

match_original_cells <- match(
  colnames(fly),
  colnames(fly_orig)
)
fly$author_active_ident <- as.character(Idents(fly_orig))[match_original_cells]

fly <- add_author_reductions(
  fly,
  fly_orig,
  reductions = c("umap", "tsne")
)

rm(fly_orig)
gc()


# ---------------------------------------------------------------------
# 4. 归一化并保存注释对象
# ---------------------------------------------------------------------
cat("[fly] normalizing RNA for downstream DotPlot/visualization\n")
fly <- NormalizeData(fly, verbose = FALSE)
saveRDS(fly, FLY_ANNOTATED_RDS)


# ---------------------------------------------------------------------
# 5. 保存注释统计表
# ---------------------------------------------------------------------
fly_group_counts <- summarise_group_counts(
  fly,
  "comparison_group"
)
write.csv(
  fly_group_counts,
  file.path(TABLE_DIR, "fly_group_counts_v2.csv"),
  row.names = FALSE
)

fly_crosswalk <- fly@meta.data %>%
  count(
    author_label,
    author_major_group,
    comparison_group,
    name = "n"
  ) %>%
  mutate(percent = round(100 * n / sum(n), 3)) %>%
  arrange(desc(n))
write.csv(
  fly_crosswalk,
  file.path(TABLE_DIR, "fly_annotation_crosswalk_v2.csv"),
  row.names = FALSE
)

fly_region <- fly@meta.data %>%
  count(brain_region, comparison_group, name = "n") %>%
  arrange(desc(n))
write.csv(
  fly_region,
  file.path(TABLE_DIR, "fly_brain_region_by_group_v2.csv"),
  row.names = FALSE
)


# ---------------------------------------------------------------------
# 6. 保存 UMAP 和 tSNE
# ---------------------------------------------------------------------
if ("author_umap" %in% Reductions(fly)) {
  fly_umap <- DimPlot(
    fly,
    reduction = "author_umap",
    group.by = "comparison_group",
    cols = GROUP_COLORS,
    label = TRUE,
    repel = TRUE,
    pt.size = 0.2,
    raster = FALSE
  ) +
    ggtitle("Drosophila central brain: comparison group v2")

  ggsave(
    file.path(FIG_DIR, "fly_comparison_group_umap_v2.pdf"),
    fly_umap,
    width = 10,
    height = 8
  )
}

if ("author_tsne" %in% Reductions(fly)) {
  fly_tsne <- DimPlot(
    fly,
    reduction = "author_tsne",
    group.by = "comparison_group",
    cols = GROUP_COLORS,
    label = TRUE,
    repel = TRUE,
    pt.size = 0.2,
    raster = FALSE
  ) +
    ggtitle("Drosophila central brain: comparison group v2")

  ggsave(
    file.path(FIG_DIR, "fly_comparison_group_tsne_v2.pdf"),
    fly_tsne,
    width = 10,
    height = 8
  )
}


# ---------------------------------------------------------------------
# 7. 分组差异基因与标记基因气泡图
# ---------------------------------------------------------------------
Idents(fly) <- "comparison_group"

fly_markers <- FindAllMarkers(
  fly,
  only.pos = TRUE,
  min.pct = 0.15,
  logfc.threshold = 0.25,
  test.use = "wilcox"
)

markers_significant <- fly_markers %>%
  filter(p_val_adj < 0.05) %>%
  distinct(cluster, gene, .keep_all = TRUE) %>%
  select(cluster, gene, everything())

top_markers <- fly_markers %>%
  filter(p_val_adj < 0.05) %>%
  group_by(cluster) %>%
  slice_min(
    p_val_adj,
    n = 20,
    with_ties = FALSE
  ) %>%
  ungroup()

write.csv(
  markers_significant,
  file.path(TABLE_DIR, "fly_Markers_sigs_wide.csv"),
  row.names = FALSE,
  na = "NA"
)
write.csv(
  top_markers,
  file.path(TABLE_DIR, "fly_top_markers_top20.csv"),
  row.names = FALSE
)

markers_dotplot <- list(
  Glia = c("axo", "Gs2", "Eaat1", "repo"),
  Kenyon = c("CG32204", "Pka-C1", "Ey", "Dop1R2"),
  Monoaminergic = c("Vmat", "ple", "DAT", "Tdc2"),
  Clock = c("tim", "Dh44", "VRI", "PDFR"),
  OPN = c("SiaT", "otp", "acj6", "C15"),
  Poxn = c("pde6", "Poxn", "CG14687", "DH31"),
  fru = c("fru", "MYO81F", "Fkh"),
  Neuropeptidergic = c("CCHa2", "Tk", "DH31", "ETH", "ASTA-R1"),
  Cholinergic = c("ChAT", "VAChT", "CHT"),
  Glutamatergic = c("VGlut", "CG34355", "MGLUR"),
  GABAergic = c("Gad1", "VGAT", "DIP-LAMBDA", "VG")
)

fly_dotplot <- make_marker_dotplot(
  fly,
  markers_dotplot,
  group_col = "comparison_group",
  group_levels = names(markers_dotplot)
)

ggsave(
  file.path(FIG_DIR, "fly_plot.pdf"),
  fly_dotplot,
  width = 19,
  height = 8
)

cat("[fly] done\n")

# =====================================================================
# 03. 蜜蜂注释：作者标签 + 冻结聚类 + 标记基因判定
# 原 03_annotate_bee.R
# ---------------------------------------------------------------------
# 蜜蜂注释采用两层证据：
#   1. 作者标签优先确定 Kenyon、胶质和嗅觉投射神经元；
#   2. 其余神经元沿用旧版冻结的聚类结构，用标记基因重新判定分组。
#
# 冻结聚类是为了保持与旧版结果的可比性。若重新聚类，聚类编号和细胞
# 归属都会变化，旧注释就无法直接复核。
# =====================================================================

if (!exists("BEE_CONVERTED")) {
  stop("请先执行本文件第 00 节（配置）")
}
if (!exists("add_author_reductions")) {
  stop("请先执行本文件第 01 节（工具函数）")
}

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tibble)
})


# ---------------------------------------------------------------------
# 作者标签到粗分组、细胞身份、脑区和置信度的映射
# ---------------------------------------------------------------------
collapse_bee_author <- function(labels) {
  author_label <- as.character(labels)

  major_map <- c(
    setNames(rep("Kenyon", length(BEE_KC_LABELS)), BEE_KC_LABELS),
    setNames(rep("Glia", length(BEE_GLIA_LABELS)), BEE_GLIA_LABELS),
    setNames(
      rep("Olfactory projection neurons", length(BEE_OPN_LABELS)),
      BEE_OPN_LABELS
    ),
    "Pm1/Pm2/Pm3 neurons" = "Pm neurons",
    "cholinergic neurons" = "Cholinergic",
    setNames(
      rep("Optic lobe neurons", length(BEE_OPTIC_LABELS)),
      BEE_OPTIC_LABELS
    ),
    setNames(
      rep("Retinal cells", length(BEE_RETINA_LABELS)),
      BEE_RETINA_LABELS
    )
  )

  author_major_group <- unname(major_map[author_label])
  author_major_group[is.na(author_major_group)] <- "Unannotated"

  identity_map <- c(
    "Kenyon cells" = "Kenyon",
    "non-compact Kenyon cells" = "Kenyon_noncompact",
    "inner-compact Kenyon cells" = "Kenyon_innercompact",
    "astrocyte-like glia" = "Glia_astrocyte",
    "cortex glia" = "Glia_cortex",
    "perineurial glia" = "Glia_perineurial",
    "subperineurial glia" = "Glia_subperineurial",
    "unannotated sws-expressing" = "Glia_sws",
    "adPNs" = "OPN_adPN",
    "lPNs" = "OPN_lPN",
    "Pm1/Pm2/Pm3 neurons" = "Pm",
    "cholinergic neurons" = "Cholinergic_neuron",
    "T1 neurons" = "Optic_T1",
    "T4/T5 neurons" = "Optic_T4_T5",
    "Mi1 neurons" = "Optic_Mi1",
    "C2/C3 neurons" = "Optic_C2_C3",
    "unannotated optic lobe" = "Optic_unannotated",
    "retinal cells" = "Retinal",
    "unannotated" = "Unannotated"
  )

  cell_identity <- unname(identity_map[author_label])
  unknown_identity <- is.na(cell_identity)
  cell_identity[unknown_identity] <- author_label[unknown_identity]

  # 默认把作者对象中的细胞视为中央脑样细胞，再用明确标签覆盖。
  brain_region <- rep("central_brain_like", length(author_label))
  brain_region[author_label %in% BEE_RETINA_LABELS] <- "retina"
  brain_region[author_label %in% BEE_OPTIC_LABELS] <- "optic_lobe"
  brain_region[author_label == "unannotated"] <- "unknown"

  region_confidence <- rep("low", length(author_label))
  region_confidence[author_label %in% BEE_RETINA_LABELS] <- "high"
  region_confidence[author_label %in% BEE_OPTIC_LABELS] <- "high"
  region_confidence[author_label %in% BEE_KC_LABELS] <- "high"
  region_confidence[author_label %in% BEE_OPN_LABELS] <- "high"
  region_confidence[
    author_label == "Pm1/Pm2/Pm3 neurons"
  ] <- "high"
  region_confidence[
    author_label == "cholinergic neurons"
  ] <- "medium"
  region_confidence[author_label == "unannotated"] <- "unknown"

  region_source <- rep("author_label_unknown", length(author_label))
  region_source[author_label %in% BEE_RETINA_LABELS] <-
    "author_label_retina"
  region_source[author_label %in% BEE_OPTIC_LABELS] <-
    "author_label_optic_lobe"
  region_source[author_label %in% BEE_KC_LABELS] <-
    "author_label_kenyon"
  region_source[author_label %in% BEE_OPN_LABELS] <-
    "author_label_olfactory_projection"
  region_source[author_label == "Pm1/Pm2/Pm3 neurons"] <-
    "author_label_pm"
  region_source[author_label == "cholinergic neurons"] <-
    "author_label_generic_cholinergic"
  region_source[author_label %in% BEE_GLIA_LABELS] <-
    "author_label_glia_assumed_central"

  tibble(
    author_label = author_label,
    author_major_group = author_major_group,
    cell_identity = cell_identity,
    brain_region = brain_region,
    region_confidence = region_confidence,
    region_source = region_source
  )
}


# ---------------------------------------------------------------------
# 忽略缺失值的最大值、最小值和 p 值格式化
# ---------------------------------------------------------------------
max_na <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0) {
    return(NA_real_)
  }
  max(x)
}

min_na <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0) {
    return(NA_real_)
  }
  min(x)
}

fmt_p <- function(x) {
  ifelse(
    is.na(x),
    "NA",
    formatC(x, format = "e", digits = 1)
  )
}


# ---------------------------------------------------------------------
# 根据标记基因证据判定每个冻结聚类的分组
# ---------------------------------------------------------------------
# 判定顺序沿用旧流程：单胺类、OPN、Poxn、fru、Clock、神经肽，
# 最后才判断三种经典神经递质。越靠前的规则优先级越高。
get_cluster_evidence <- function(
    sub,
    marker_tab,
    marker_sets = MARKER_SETS
) {
  all_markers <- unique(unlist(marker_sets, use.names = FALSE))
  all_markers <- intersect(all_markers, rownames(sub))

  clusters <- sort(
    unique(as.numeric(as.character(sub$seurat_clusters)))
  )
  clusters <- as.character(clusters)

  # 一次性取得每个聚类、每个标记基因的平均表达和表达比例。
  dot <- DotPlot(
    sub,
    features = all_markers,
    group.by = "seurat_clusters",
    assay = "RNA"
  )$data
  dot$cluster <- as.character(dot$id)
  dot$gene <- as.character(dot$features.plot)
  dot$pct <- as.numeric(dot$pct.exp) / 100

  markers <- marker_tab
  markers$cluster <- as.character(markers$cluster)
  markers$gene <- as.character(markers$gene)
  markers$p_val_adj <- as.numeric(markers$p_val_adj)
  markers$avg_log2FC <- as.numeric(markers$avg_log2FC)

  # 先铺满所有聚类和基因组合，再连接表达比例与差异检验结果。
  grid <- expand.grid(
    cluster = clusters,
    gene = all_markers,
    stringsAsFactors = FALSE
  )
  tab <- merge(
    grid,
    dot[, c("cluster", "gene", "pct")],
    by = c("cluster", "gene"),
    all.x = TRUE,
    sort = FALSE
  )
  tab <- merge(
    tab,
    markers[, c("cluster", "gene", "avg_log2FC", "p_val_adj")],
    by = c("cluster", "gene"),
    all.x = TRUE,
    sort = FALSE
  )

  # 理论上每个聚类和基因只有一行，这里保留原有去重保护。
  tab <- tab[
    !duplicated(tab[, c("cluster", "gene")]),
    ,
    drop = FALSE
  ]
  tab$pct[is.na(tab$pct)] <- 0

  pct <- matrix(
    0,
    nrow = length(clusters),
    ncol = length(all_markers),
    dimnames = list(clusters, all_markers)
  )
  padj <- matrix(
    NA_real_,
    nrow = length(clusters),
    ncol = length(all_markers),
    dimnames = list(clusters, all_markers)
  )
  pct[cbind(tab$cluster, tab$gene)] <- tab$pct
  padj[cbind(tab$cluster, tab$gene)] <- tab$p_val_adj

  # 配置中存在、但对象中没有的基因补为 0 表达和缺失 p 值，
  # 这样判定时会自然按“无证据”处理。
  configured_markers <- unique(
    unlist(marker_sets, use.names = FALSE)
  )
  missing_genes <- setdiff(configured_markers, all_markers)

  if (length(missing_genes) > 0) {
    pct <- cbind(
      pct,
      matrix(
        0,
        nrow = nrow(pct),
        ncol = length(missing_genes),
        dimnames = list(NULL, missing_genes)
      )
    )
    padj <- cbind(
      padj,
      matrix(
        NA_real_,
        nrow = nrow(padj),
        ncol = length(missing_genes),
        dimnames = list(NULL, missing_genes)
      )
    )
  }

  # 计算每个聚类内部各作者标签的占比。
  meta <- sub@meta.data
  meta$cluster <- as.character(meta$seurat_clusters)

  composition <- as.data.frame(
    table(
      cluster = meta$cluster,
      label = meta$bee_annotation
    ),
    stringsAsFactors = FALSE
  )
  names(composition) <- c("cluster", "bee_annotation", "n")
  composition <- composition[
    composition$n > 0,
    ,
    drop = FALSE
  ]

  cluster_total <- tapply(
    composition$n,
    composition$cluster,
    sum
  )
  composition$frac <- composition$n /
    cluster_total[composition$cluster]

  evidence_rows <- vector("list", length(clusters))

  for (i in seq_along(clusters)) {
    cluster_id <- clusters[i]

    composition_this <- composition[
      composition$cluster == cluster_id,
      ,
      drop = FALSE
    ]

    if (nrow(composition_this) > 0) {
      composition_this <- composition_this[
        order(-composition_this$frac),
        ,
        drop = FALSE
      ]
      top_author <- composition_this$bee_annotation[1]
      top_author_frac <- composition_this$frac[1]
    } else {
      top_author <- NA_character_
      top_author_frac <- NA_real_
    }

    opn_rows <- composition_this[
      composition_this$bee_annotation %in% BEE_OPN_LABELS,
      ,
      drop = FALSE
    ]
    opn_author_frac <- if (nrow(opn_rows) > 0) {
      sum(opn_rows$frac)
    } else {
      0
    }

    n_cells <- sum(meta$cluster == cluster_id)

    vmat_pct <- pct[cluster_id, "VMAT"]
    vmat_padj <- padj[cluster_id, "VMAT"]
    trhn_pct <- pct[cluster_id, "TRHN"]
    trhn_padj <- padj[cluster_id, "TRHN"]
    tdc2_pct <- pct[cluster_id, "TDC2"]
    tdc2_padj <- padj[cluster_id, "TDC2"]
    dati_pct <- pct[cluster_id, "DATI"]
    dati_padj <- padj[cluster_id, "DATI"]
    fru_pct <- pct[cluster_id, "FRU"]
    fru_padj <- padj[cluster_id, "FRU"]
    cyc_pct <- pct[cluster_id, "CYC"]
    cyc_padj <- padj[cluster_id, "CYC"]
    poxn_pct <- pct[cluster_id, "POXN"]
    poxn_padj <- padj[cluster_id, "POXN"]
    chat_pct <- pct[cluster_id, "CHAT"]
    chat_padj <- padj[cluster_id, "CHAT"]
    vacht_pct <- pct[cluster_id, "VACHT"]
    vacht_padj <- padj[cluster_id, "VACHT"]
    vglut_pct <- pct[cluster_id, "VGLUT"]
    vglut_padj <- padj[cluster_id, "VGLUT"]
    gad1_pct <- pct[cluster_id, "GAD1"]
    gad1_padj <- padj[cluster_id, "GAD1"]
    vgat_pct <- pct[cluster_id, "VGAT"]
    vgat_padj <- padj[cluster_id, "VGAT"]

    ach_pct <- max_na(c(chat_pct, vacht_pct))
    ach_padj <- min_na(c(chat_padj, vacht_padj))
    gaba_pct <- max_na(c(gad1_pct, vgat_pct))
    gaba_padj <- min_na(c(gad1_padj, vgat_padj))
    ma_sub_pct <- max_na(c(trhn_pct, tdc2_pct, dati_pct))
    ma_any_padj <- min_na(
      c(vmat_padj, trhn_padj, tdc2_padj, dati_padj)
    )

    fru_support_genes <- c(
      "BRU3",
      "TEI",
      "CA-ALPHA1T",
      "CG2269",
      "JEB"
    )
    fru_support <- 0

    for (gene in fru_support_genes) {
      gene_pct <- pct[cluster_id, gene]
      gene_padj <- padj[cluster_id, gene]
      if (
        !is.na(gene_pct) &&
          !is.na(gene_padj) &&
          gene_pct >= 0.30 &&
          gene_padj < 0.05
      ) {
        fru_support <- fru_support + 1
      }
    }

    np_genes <- c("AST", "SIF", "ITP", "NPF", "EH")
    np_support <- 0

    for (gene in np_genes) {
      gene_pct <- pct[cluster_id, gene]
      gene_padj <- padj[cluster_id, gene]
      if (
        !is.na(gene_pct) &&
          !is.na(gene_padj) &&
          gene_pct >= 0.30 &&
          gene_padj < 0.05
      ) {
        np_support <- np_support + 1
      }
    }

    ma_pass <- (
      !is.na(vmat_pct) &&
        vmat_pct >= 0.15 &&
        !is.na(ma_sub_pct) &&
        ma_sub_pct >= 0.20 &&
        !is.na(ma_any_padj) &&
        ma_any_padj < 0.05
    )

    poxn_pass <- (
      !is.na(poxn_pct) &&
        poxn_pct >= 0.50 &&
        !is.na(poxn_padj) &&
        poxn_padj < 0.05
    )

    fru_pass <- (
      !is.na(fru_pct) &&
        fru_pct >= 0.20 &&
        !is.na(fru_padj) &&
        fru_padj < 0.05 &&
        fru_support >= 2
    )

    clock_pass <- (
      !is.na(cyc_pct) &&
        cyc_pct >= 0.50 &&
        !is.na(cyc_padj) &&
        cyc_padj < 0.05
    )

    np_pass <- np_support >= 2

    ach_pass <- (
      !is.na(ach_pct) &&
        ach_pct >= 0.50 &&
        !is.na(ach_padj) &&
        ach_padj < 0.05
    )

    glu_pass <- (
      !is.na(vglut_pct) &&
        vglut_pct >= 0.50 &&
        !is.na(vglut_padj) &&
        vglut_padj < 0.05
    )

    gaba_pass <- (
      !is.na(gaba_pct) &&
        gaba_pct >= 0.50 &&
        !is.na(gaba_padj) &&
        gaba_padj < 0.05
    )

    nt_classes <- sum(
      c(ach_pass, glu_pass, gaba_pass),
      na.rm = TRUE
    )

    if (ma_pass) {
      group <- "Monoaminergic"
    } else if (opn_author_frac >= 0.50) {
      group <- "OPN"
    } else if (poxn_pass) {
      group <- "Poxn"
    } else if (fru_pass) {
      group <- "fru"
    } else if (clock_pass) {
      group <- "Clock"
    } else if (np_pass) {
      group <- "Neuropeptidergic"
    } else if (nt_classes >= 2) {
      group <- "Mixed_neurotransmitter"
    } else if (nt_classes == 1 && ach_pass) {
      group <- "Cholinergic"
    } else if (nt_classes == 1 && glu_pass) {
      group <- "Glutamatergic"
    } else if (nt_classes == 1 && gaba_pass) {
      group <- "GABAergic"
    } else {
      group <- "Unresolved"
    }

    nt_max_pct <- max(
      c(ach_pct, vglut_pct, gaba_pct),
      na.rm = TRUE
    )

    if (group == "Unresolved") {
      confidence <- "Unresolved"
    } else if (group == "Mixed_neurotransmitter") {
      confidence <- "Low"
    } else if (
      group == "Monoaminergic" &&
        isTRUE(vmat_pct >= 0.25) &&
        isTRUE(ma_sub_pct >= 0.30)
    ) {
      confidence <- "High"
    } else if (group == "Monoaminergic") {
      confidence <- "Medium"
    } else if (
      group == "OPN" &&
        isTRUE(opn_author_frac >= 0.90)
    ) {
      confidence <- "High"
    } else if (group == "OPN") {
      confidence <- "Medium"
    } else if (
      group == "fru" &&
        isTRUE(fru_pct >= 0.30) &&
        fru_support >= 3
    ) {
      confidence <- "High"
    } else if (group == "fru") {
      confidence <- "Medium"
    } else if (
      group %in% c(
        "Cholinergic",
        "Glutamatergic",
        "GABAergic"
      ) &&
        isTRUE(nt_max_pct >= 0.70)
    ) {
      confidence <- "Medium"
    } else {
      confidence <- "Low"
    }

    evidence <- paste0(
      "top_author=",
      top_author,
      "(",
      round(100 * top_author_frac, 1),
      "%); ",
      "VMAT=",
      round(100 * vmat_pct, 1),
      "%/padj=",
      fmt_p(vmat_padj),
      "; ",
      "MA_sub_max=",
      round(100 * ma_sub_pct, 1),
      "%; ",
      "FRU=",
      round(100 * fru_pct, 1),
      "%/padj=",
      fmt_p(fru_padj),
      "; ",
      "fru_support=",
      fru_support,
      "; ",
      "CYC=",
      round(100 * cyc_pct, 1),
      "%; ",
      "POXN=",
      round(100 * poxn_pct, 1),
      "%; ",
      "NP_support=",
      np_support,
      "; ",
      "ACh=",
      round(100 * ach_pct, 1),
      "%/padj=",
      fmt_p(ach_padj),
      "; ",
      "Glu=",
      round(100 * vglut_pct, 1),
      "%/padj=",
      fmt_p(vglut_padj),
      "; ",
      "GABA=",
      round(100 * gaba_pct, 1),
      "%/padj=",
      fmt_p(gaba_padj),
      "; ",
      "NT_classes=",
      nt_classes
    )

    evidence_rows[[i]] <- tibble(
      cluster = cluster_id,
      n_cells = n_cells,
      top_author = top_author,
      top_author_frac = top_author_frac,
      OPN_author_frac = opn_author_frac,
      VMAT_pct = vmat_pct,
      TRHN_pct = trhn_pct,
      TDC2_pct = tdc2_pct,
      DATI_pct = dati_pct,
      MA_sub_pct = ma_sub_pct,
      FRU_pct = fru_pct,
      fru_support = fru_support,
      CYC_pct = cyc_pct,
      POXN_pct = poxn_pct,
      NP_support = np_support,
      ACh_pct = ach_pct,
      Glu_pct = vglut_pct,
      GABA_pct = gaba_pct,
      nt_classes = nt_classes,
      comparison_group = group,
      annotation_confidence = confidence,
      marker_evidence = evidence
    )
  }

  bind_rows(evidence_rows)
}


# ---------------------------------------------------------------------
# 1. 读取输入对象
# ---------------------------------------------------------------------
cat(
  paste0(
    "[bee] reading converted object, frozen neuron clusters ",
    "and cluster markers\n"
  )
)
bee <- readRDS(BEE_CONVERTED)
DefaultAssay(bee) <- "RNA"

bee_sub <- readRDS(BEE_SUB_CLUSTERS)
marker_tab <- readRDS(BEE_CLUSTER_MARKERS)

if (anyDuplicated(colnames(bee))) {
  stop("蜜蜂对象存在重复细胞名，后续按名称对齐会错位。")
}


# ---------------------------------------------------------------------
# 2. 添加作者标签对应的粗分组与脑区
# ---------------------------------------------------------------------
cat(
  paste0(
    "[bee] step 1: author label -> coarse major group + brain region\n"
  )
)
bee_meta <- collapse_bee_author(bee$bee_annotation)
bee@meta.data <- cbind(bee@meta.data, bee_meta)


# ---------------------------------------------------------------------
# 3. 搬运作者降维与作者标签
# ---------------------------------------------------------------------
cat("[bee] attaching author PCA/UMAP and author cluster labels\n")
bee_orig <- readRDS(BEE_ORIGINAL)

bee_cells_in_original <- match(
  colnames(bee),
  colnames(bee_orig)
)
bee$author_integrated_cluster <-
  as.character(bee_orig$integrated_snn_res.0.8)[bee_cells_in_original]
bee$author_celltype_major <-
  as.character(bee_orig$celltype_major)[bee_cells_in_original]

bee <- add_author_reductions(
  bee,
  bee_orig,
  reductions = c("pca", "umap")
)

rm(bee_orig)
gc()


# ---------------------------------------------------------------------
# 4. 将旧版冻结聚类编号挂到细胞上
# ---------------------------------------------------------------------
cat(
  paste0(
    "[bee] adding frozen neuron cluster IDs ",
    "from 02.Bee_Cell_Annotation\n"
  )
)
bee$neuron_cluster_id <- NA_character_

common_cells <- intersect(
  colnames(bee),
  colnames(bee_sub)
)
bee$neuron_cluster_id[match(common_cells, colnames(bee))] <-
  as.character(bee_sub$seurat_clusters)[
    match(common_cells, colnames(bee_sub))
  ]


# ---------------------------------------------------------------------
# 5. 计算每个冻结聚类的标记基因证据
# ---------------------------------------------------------------------
cat("[bee] computing cluster-level marker evidence\n")
cluster_evidence <- get_cluster_evidence(
  bee_sub,
  marker_tab,
  MARKER_SETS
)
write.csv(
  cluster_evidence,
  file.path(TABLE_DIR, "bee_cluster_evidence_v2.csv"),
  row.names = FALSE
)

# 把判定规则单独保存，方便复核每一个分组标签的来源。
marker_rules <- tibble(
  group = c(
    "Kenyon",
    "Glia",
    "OPN",
    "Monoaminergic",
    "fru",
    "Clock",
    "Poxn",
    "Neuropeptidergic",
    "Cholinergic",
    "Glutamatergic",
    "GABAergic",
    "Mixed_neurotransmitter"
  ),
  rule = c(
    "author label: Kenyon cells / inner-compact / non-compact",
    paste0(
      "author label: astrocyte-like, cortex, perineurial, ",
      "subperineurial, unannotated sws-expressing"
    ),
    paste0(
      "author label: adPNs or lPNs; OPN is defined here ",
      "as olfactory projection neuron"
    ),
    paste0(
      "VMAT pct >= 15% AND max(TRHN,TDC2,DATI) pct >= 20% ",
      "AND at least one MA marker p_adj < 0.05"
    ),
    paste0(
      "FRU pct >= 20% AND FRU p_adj < 0.05 AND >= 2 ",
      "supporting markers (BRU3/TEI/CA-ALPHA1T/CG2269/JEB) ",
      "at pct >= 30% and p_adj < 0.05"
    ),
    paste0(
      "CYC pct >= 50% AND CYC p_adj < 0.05; ",
      "CLK/TIM/PER/DH44 are absent after ortholog mapping, ",
      "so this rule is intentionally strict"
    ),
    "POXN pct >= 50% and p_adj < 0.05",
    ">= 2 of AST/SIF/ITP/NPF/EH at pct >= 30% and p_adj < 0.05",
    paste0(
      "ACh pct >= 50% (CHAT or VACHT) and min p_adj < 0.05; ",
      "only if no other class passes"
    ),
    paste0(
      "VGLUT pct >= 50% and p_adj < 0.05; ",
      "only if no other class passes"
    ),
    paste0(
      "GABA pct >= 50% (GAD1 or VGAT) and min p_adj < 0.05; ",
      "only if no other class passes"
    ),
    ">= 2 of ACh/Glu/GABA rules pass"
  ),
  note = c(
    "cell-level author anchor",
    "cell-level author anchor",
    "cell-level author anchor",
    "frozen 42-cluster assignment",
    "frozen 42-cluster assignment",
    "frozen 42-cluster assignment",
    "frozen 42-cluster assignment",
    "frozen 42-cluster assignment",
    "frozen 42-cluster assignment",
    "frozen 42-cluster assignment",
    "frozen 42-cluster assignment",
    "retained but excluded from main comparison"
  )
)
write.csv(
  marker_rules,
  file.path(TABLE_DIR, "bee_marker_rules_v2.csv"),
  row.names = FALSE
)


# ---------------------------------------------------------------------
# 6. 把聚类判定结果分配到细胞
# ---------------------------------------------------------------------
cluster_group_map <- setNames(
  cluster_evidence$comparison_group,
  cluster_evidence$cluster
)
cluster_confidence_map <- setNames(
  cluster_evidence$annotation_confidence,
  cluster_evidence$cluster
)
cluster_evidence_map <- setNames(
  cluster_evidence$marker_evidence,
  cluster_evidence$cluster
)

# 先给所有细胞一个未解析状态，再按证据强度逐层覆盖。
bee$comparison_group <- "Unresolved"
bee$annotation_confidence <- "Unresolved"
bee$annotation_source <- "unresolved"
bee$marker_evidence <- "no_evidence"

cat(
  paste0(
    "[bee] step 2: assign non-KC/glia neurons from frozen clusters\n"
  )
)
cells_with_cluster <- !is.na(bee$neuron_cluster_id)
bee$comparison_group[cells_with_cluster] <- unname(
  cluster_group_map[bee$neuron_cluster_id[cells_with_cluster]]
)
bee$annotation_confidence[cells_with_cluster] <- unname(
  cluster_confidence_map[bee$neuron_cluster_id[cells_with_cluster]]
)
bee$annotation_source[cells_with_cluster] <-
  "frozen_cluster_marker_v2"
bee$marker_evidence[cells_with_cluster] <- unname(
  cluster_evidence_map[bee$neuron_cluster_id[cells_with_cluster]]
)

# Kenyon 和胶质由作者标签直接覆盖，因为这两类标签最可靠。
cat(
  paste0(
    "[bee] applying author-label anchors for KC, Glia ",
    "and OPN/adPN+lPN\n"
  )
)
author_kc_or_glia <- bee$author_major_group %in%
  c("Kenyon", "Glia")
bee$comparison_group[author_kc_or_glia] <-
  bee$author_major_group[author_kc_or_glia]
bee$annotation_confidence[author_kc_or_glia] <- "High"
bee$annotation_source[author_kc_or_glia] <- "author_label"
bee$marker_evidence[author_kc_or_glia] <- "author_label_only"

# 这里 OPN 专指作者标注的 adPN 和 lPN。
author_opn <- bee$author_label %in% BEE_OPN_LABELS
bee$comparison_group[author_opn] <- "OPN"
bee$annotation_confidence[author_opn] <- "High"
bee$annotation_source[author_opn] <-
  "author_label_olfactory_projection"
bee$marker_evidence[author_opn] <-
  "author_label=adPN/lPN; OPN = olfactory projection neuron"


# ---------------------------------------------------------------------
# 7. 因子化和两个筛选口径
# ---------------------------------------------------------------------
# 作者粗分组保留作者自己的分类顺序。
bee$author_major_group <- factor(
  bee$author_major_group,
  levels = c(
    "Glia",
    "Kenyon",
    "Olfactory projection neurons",
    "Pm neurons",
    "Cholinergic",
    "Optic lobe neurons",
    "Retinal cells",
    "Unannotated"
  )
)

bee$comparison_group <- factor(
  bee$comparison_group,
  levels = GROUP_LEVELS
)
bee$brain_region <- factor(
  bee$brain_region,
  levels = c("central_brain_like", "optic_lobe", "retina", "unknown")
)
bee$region_confidence <- factor(
  bee$region_confidence,
  levels = c("high", "medium", "low", "unknown")
)
bee$annotation_confidence <- factor(
  bee$annotation_confidence,
  levels = c("High", "Medium", "Low", "Unresolved")
)

bee$include_central_brain_like <-
  bee$brain_region == "central_brain_like"

# 严格主比较集：中央脑样、分组已解析、置信度为 High 或 Medium。
bee$include_main_comparison <- (
  bee$include_central_brain_like &
    bee$comparison_group %in% setdiff(
      GROUP_LEVELS,
      c("Mixed_neurotransmitter", "Unresolved")
    ) &
    bee$annotation_confidence %in% c("High", "Medium")
)

# 宽口径主比较集：只排除明确的视叶和视网膜，保留脑区未知的细胞。
bee$include_nonoptic_main <- (
  !bee$brain_region %in% c("optic_lobe", "retina") &
    bee$comparison_group %in% setdiff(
      GROUP_LEVELS,
      c("Mixed_neurotransmitter", "Unresolved")
    ) &
    bee$annotation_confidence %in% c("High", "Medium")
)


# ---------------------------------------------------------------------
# 8. 添加旧版 v1 标签
# ---------------------------------------------------------------------
cat("[bee] adding v1 labels for side-by-side audit\n")
v1 <- readRDS(BEE_V1_ANNOTATED)

bee$v1_major_group <- as.character(v1$bee_major_annotation)[
  match(colnames(bee), colnames(v1))
]

rm(v1)
gc()


# ---------------------------------------------------------------------
# 9. 归一化、计算 tSNE 并保存对象
# ---------------------------------------------------------------------
cat("[bee] normalizing RNA for visualization\n")
bee <- NormalizeData(bee, verbose = FALSE)
bee <- RunTSNE(
  bee,
  reduction = "author_pca",
  dims = 1:50,
  min.dist = 0.75
)

saveRDS(bee, BEE_ANNOTATED_RDS)


# ---------------------------------------------------------------------
# 10. 保存注释统计表
# ---------------------------------------------------------------------
all_counts <- summarise_group_counts(
  bee,
  "comparison_group"
)
write.csv(
  all_counts,
  file.path(TABLE_DIR, "bee_group_counts_all_v2.csv"),
  row.names = FALSE
)

region_counts <- bee@meta.data %>%
  count(brain_region, name = "n") %>%
  mutate(percent = round(100 * n / sum(n), 2))
write.csv(
  region_counts,
  file.path(TABLE_DIR, "bee_brain_region_counts_v2.csv"),
  row.names = FALSE
)

author_major_counts <- bee@meta.data %>%
  count(author_major_group, brain_region, name = "n") %>%
  arrange(desc(n))
write.csv(
  author_major_counts,
  file.path(TABLE_DIR, "bee_author_major_region_counts_v2.csv"),
  row.names = FALSE
)

author_to_group <- bee@meta.data %>%
  count(
    author_label,
    author_major_group,
    comparison_group,
    brain_region,
    name = "n"
  ) %>%
  group_by(author_label) %>%
  mutate(percent_within_author = round(100 * n / sum(n), 2)) %>%
  ungroup() %>%
  arrange(author_label, desc(n))
write.csv(
  author_to_group,
  file.path(TABLE_DIR, "bee_annotation_crosswalk_v2.csv"),
  row.names = FALSE
)

v1_v2 <- as.data.frame(
  table(
    v1_major_group = bee$v1_major_group,
    v2_group = bee$comparison_group,
    useNA = "ifany"
  )
)
write.csv(
  v1_v2,
  file.path(TABLE_DIR, "bee_v1_v2_group_crosstab.csv"),
  row.names = FALSE
)

unresolved_by_author <- bee@meta.data %>%
  filter(comparison_group == "Unresolved") %>%
  count(
    author_label,
    author_major_group,
    brain_region,
    name = "n"
  ) %>%
  arrange(desc(n))
write.csv(
  unresolved_by_author,
  file.path(TABLE_DIR, "bee_unresolved_by_author_v2.csv"),
  row.names = FALSE
)

main_summary <- bee@meta.data %>%
  group_by(
    comparison_group,
    annotation_confidence,
    brain_region
  ) %>%
  summarise(n = n(), .groups = "drop") %>%
  arrange(comparison_group, desc(n))
write.csv(
  main_summary,
  file.path(TABLE_DIR, "bee_group_confidence_region_summary_v2.csv"),
  row.names = FALSE
)

cat("[bee] done\n")

# =====================================================================
# 04. 蜜蜂子集：central / nonoptic / main / nonoptic_main
# 原 04_central_subset.R
# ---------------------------------------------------------------------
# 从注释完成的蜜蜂对象中切出四个分析子集：
#   central       只保留 central_brain_like；
#   nonoptic      排除视叶和视网膜，但保留脑区未知的细胞；
#   main          中央脑样、分组已解析、置信度为 High 或 Medium；
#   nonoptic_main 非视叶宽口径，同时要求分组已解析且置信度合格。
# =====================================================================

if (!exists("BEE_ANNOTATED_RDS")) {
  stop("请先执行本文件第 00 节（配置）")
}
if (!exists("make_marker_dotplot")) {
  stop("请先执行本文件第 01 节（工具函数）")
}
if (!file.exists(BEE_ANNOTATED_RDS)) {
  stop("请先执行本文件第 03 节（蜜蜂注释）并生成注释对象。")
}

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
})


# ---------------------------------------------------------------------
# 1. 读取注释完成的蜜蜂对象
# ---------------------------------------------------------------------
cat("[central] reading annotation v2\n")
bee <- readRDS(BEE_ANNOTATED_RDS)


# ---------------------------------------------------------------------
# 2. 按四个口径取出细胞名
# ---------------------------------------------------------------------
# 先只提取细胞名并打印数量，确认筛选结果后再切对象。
central_cells <- colnames(bee)[bee$include_central_brain_like]
nonoptic_cells <- colnames(bee)[
  !bee$brain_region %in% c("optic_lobe", "retina")
]
main_cells <- colnames(bee)[bee$include_main_comparison]
nonoptic_main_cells <- colnames(bee)[bee$include_nonoptic_main]

cat(
  "[central] central_brain_like cells:",
  length(central_cells),
  "\n"
)
cat(
  "[central] non-optic/retina cells:",
  length(nonoptic_cells),
  "\n"
)
cat(
  "[central] main-comparison cells:",
  length(main_cells),
  "\n"
)
cat(
  "[central] non-optic broad main-comparison cells:",
  length(nonoptic_main_cells),
  "\n"
)


# ---------------------------------------------------------------------
# 3. 切出四个子集并保存
# ---------------------------------------------------------------------
bee_central <- subset(bee, cells = central_cells)
bee_nonoptic <- subset(bee, cells = nonoptic_cells)
bee_main <- subset(bee, cells = main_cells)
bee_nonoptic_main <- subset(bee, cells = nonoptic_main_cells)

saveRDS(bee_central, BEE_CENTRAL_RDS)
saveRDS(bee_nonoptic, BEE_NONOPTIC_RDS)
saveRDS(bee_main, BEE_MAIN_RDS)
saveRDS(bee_nonoptic_main, BEE_NONOPTIC_MAIN_RDS)


# ---------------------------------------------------------------------
# 4. 保存每个子集的分组细胞数
# ---------------------------------------------------------------------
write.csv(
  summarise_group_counts(bee_central, "comparison_group"),
  file.path(TABLE_DIR, "bee_central_group_counts_v2.csv"),
  row.names = FALSE
)
write.csv(
  summarise_group_counts(bee_nonoptic, "comparison_group"),
  file.path(TABLE_DIR, "bee_nonoptic_group_counts_v2.csv"),
  row.names = FALSE
)
write.csv(
  summarise_group_counts(bee_main, "comparison_group"),
  file.path(TABLE_DIR, "bee_main_group_counts_v2.csv"),
  row.names = FALSE
)
write.csv(
  summarise_group_counts(bee_nonoptic_main, "comparison_group"),
  file.path(TABLE_DIR, "bee_nonoptic_main_group_counts_v2.csv"),
  row.names = FALSE
)


# ---------------------------------------------------------------------
# 5. 检查子集内部的注释构成与排除情况
# ---------------------------------------------------------------------
central_author <- bee_central@meta.data %>%
  count(
    author_label,
    author_major_group,
    comparison_group,
    name = "n"
  ) %>%
  group_by(author_label) %>%
  mutate(percent_within_author = round(100 * n / sum(n), 2)) %>%
  ungroup() %>%
  arrange(author_label, desc(n))
write.csv(
  central_author,
  file.path(TABLE_DIR, "bee_central_author_crosswalk_v2.csv"),
  row.names = FALSE
)

excluded <- bee@meta.data %>%
  filter(!include_central_brain_like) %>%
  count(
    brain_region,
    author_label,
    author_major_group,
    name = "n_excluded"
  ) %>%
  arrange(desc(n_excluded))
write.csv(
  excluded,
  file.path(TABLE_DIR, "bee_central_excluded_cells_v2.csv"),
  row.names = FALSE
)

central_summary <- bee_central@meta.data %>%
  group_by(
    brain_region,
    comparison_group,
    annotation_confidence
  ) %>%
  summarise(n = n(), .groups = "drop") %>%
  arrange(comparison_group, desc(n))
write.csv(
  central_summary,
  file.path(TABLE_DIR, "bee_central_group_confidence_v2.csv"),
  row.names = FALSE
)


# ---------------------------------------------------------------------
# 6. 保存非视叶宽口径主比较集的 UMAP 和 tSNE
# ---------------------------------------------------------------------
if ("author_umap" %in% Reductions(bee_nonoptic_main)) {
  bee_umap <- DimPlot(
    bee_nonoptic_main,
    reduction = "author_umap",
    group.by = "comparison_group",
    cols = GROUP_COLORS,
    label = TRUE,
    repel = TRUE,
    pt.size = 0.2,
    raster = FALSE
  ) +
    ggtitle("Bee non-optic broad main set: comparison group v2")

  ggsave(
    file.path(
      FIG_DIR,
      "bee_nonoptic_main_comparison_group_umap_v2.pdf"
    ),
    bee_umap,
    width = 10,
    height = 8
  )
}

if ("tsne" %in% Reductions(bee_nonoptic_main)) {
  bee_tsne <- DimPlot(
    bee_nonoptic_main,
    reduction = "tsne",
    group.by = "comparison_group",
    cols = GROUP_COLORS,
    label = TRUE,
    repel = TRUE,
    pt.size = 0.2,
    raster = FALSE
  ) +
    ggtitle("Bee non-optic broad main set: comparison group v2")

  ggsave(
    file.path(
      FIG_DIR,
      "bee_nonoptic_main_comparison_group_tsne_v2.pdf"
    ),
    bee_tsne,
    width = 10,
    height = 8
  )
}


# ---------------------------------------------------------------------
# 7. 非视叶宽口径主比较集的分组差异基因
# ---------------------------------------------------------------------
# 这里必须在重新设置气泡图因子顺序之前做差异分析，
# 否则少数分组会因为不在气泡图列表中而被当作 NA 排除。
Idents(bee_nonoptic_main) <- "comparison_group"

bee_markers <- FindAllMarkers(
  bee_nonoptic_main,
  only.pos = TRUE,
  min.pct = 0.15,
  logfc.threshold = 0.25,
  test.use = "wilcox"
)

markers_significant <- bee_markers %>%
  filter(p_val_adj < 0.05) %>%
  distinct(cluster, gene, .keep_all = TRUE) %>%
  select(cluster, gene, everything())

top_markers <- bee_markers %>%
  filter(p_val_adj < 0.05) %>%
  group_by(cluster) %>%
  slice_min(
    p_val_adj,
    n = 20,
    with_ties = FALSE
  ) %>%
  ungroup()

write.csv(
  markers_significant,
  file.path(TABLE_DIR, "bee_Markers_sigs_wide.csv"),
  row.names = FALSE,
  na = "NA"
)
write.csv(
  top_markers,
  file.path(TABLE_DIR, "bee_top_markers_top20.csv"),
  row.names = FALSE
)


# ---------------------------------------------------------------------
# 8. 标记基因气泡图
# ---------------------------------------------------------------------
markers_dotplot <- list(
  Glia = c("CG40470", "Eaat-2", "Tpx-4", "LOC410151"),
  Kenyon = c("Pka-C1", "AC78C", "LOC410947", "CG33958"),
  Monoaminergic = c("BMA", "5-ht7", "Vmat", "LOC113219352"),
  OPN = c("acj6", "LOC412439", "AL"),
  fru = c("fru", "TROL", "LOC409095"),
  Cholinergic = c("ChAT", "VAChT", "LOC408963"),
  GABAergic = c("Gad1", "VGAT", "DIP-DELTA")
)

bee_dotplot <- make_marker_dotplot(
  bee_nonoptic_main,
  markers_dotplot,
  group_col = "comparison_group",
  group_levels = names(markers_dotplot)
)

ggsave(
  file.path(FIG_DIR, "bee_dotplot.pdf"),
  bee_dotplot,
  width = 15,
  height = 8
)

cat("[central] done\n")

# =====================================================================
# 05. 汇总图表：分组细胞数与细胞类型比例流向
# 原 05_summary.R
# ---------------------------------------------------------------------
# 本节汇总前面生成的统计表，并绘制两张跨物种概览图：
#   1. 果蝇、蜜蜂中央脑样集合和非视叶宽口径集合的分组细胞数；
#   2. 果蝇与蜜蜂非视叶宽口径集合的细胞类型比例流向图。
#
# 本节不重新执行细胞注释，只读取已有表格和对象。
# =====================================================================

if (!exists("TABLE_DIR")) {
  stop("请先执行本文件第 00 节（配置）")
}
if (!exists("summarise_group_counts")) {
  stop("请先执行本文件第 01 节（工具函数）")
}
if (
  !file.exists(FLY_ANNOTATED_RDS) ||
    !file.exists(BEE_NONOPTIC_MAIN_RDS)
) {
  stop("请先完成 02、03 和 04，确保汇总所需的注释对象已生成。")
}

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tibble)
  library(ggplot2)
  library(ggalluvial)
})


# ---------------------------------------------------------------------
# 1. 读取各步骤生成的分组计数表
# ---------------------------------------------------------------------
# 某一步尚未运行时返回空值，后续拼接会跳过对应数据集。
read_count <- function(path, source_name) {
  if (!file.exists(path)) {
    return(NULL)
  }

  count_table <- read.csv(path, check.names = FALSE)
  count_table$source <- source_name
  count_table
}

fly_counts <- read_count(
  file.path(TABLE_DIR, "fly_group_counts_v2.csv"),
  "fly_all"
)
bee_all_counts <- read_count(
  file.path(TABLE_DIR, "bee_group_counts_all_v2.csv"),
  "bee_all"
)
bee_central_counts <- read_count(
  file.path(TABLE_DIR, "bee_central_group_counts_v2.csv"),
  "bee_central"
)
bee_nonoptic_counts <- read_count(
  file.path(TABLE_DIR, "bee_nonoptic_group_counts_v2.csv"),
  "bee_nonoptic"
)
bee_main_counts <- read_count(
  file.path(TABLE_DIR, "bee_main_group_counts_v2.csv"),
  "bee_main"
)
bee_nonoptic_main_counts <- read_count(
  file.path(TABLE_DIR, "bee_nonoptic_main_group_counts_v2.csv"),
  "bee_nonoptic_main"
)

counts_long <- bind_rows(
  fly_counts,
  bee_all_counts,
  bee_central_counts,
  bee_nonoptic_counts,
  bee_main_counts,
  bee_nonoptic_main_counts
) %>%
  mutate(
    comparison_group = factor(
      comparison_group,
      levels = GROUP_LEVELS
    )
  )

write.csv(
  counts_long,
  file.path(TABLE_DIR, "cross_species_group_counts_long_v2.csv"),
  row.names = FALSE
)


# ---------------------------------------------------------------------
# 2. 将各数据集的分组数量拼成宽表
# ---------------------------------------------------------------------
# 把每个数据集的 n 和 percent 改成带前缀的列，便于横向比较。
make_wide <- function(count_table, prefix) {
  if (is.null(count_table)) {
    return(tibble(comparison_group = GROUP_LEVELS))
  }

  wide_table <- count_table[, c(
    "comparison_group",
    "n",
    "percent"
  )]
  names(wide_table)[names(wide_table) == "n"] <-
    paste0(prefix, "_n")
  names(wide_table)[names(wide_table) == "percent"] <-
    paste0(prefix, "_pct")
  wide_table$comparison_group <- factor(
    wide_table$comparison_group,
    levels = GROUP_LEVELS
  )

  wide_table
}

wide_counts <- full_join(
  make_wide(fly_counts, "fly"),
  make_wide(bee_all_counts, "bee_all"),
  by = "comparison_group"
) %>%
  full_join(
    make_wide(bee_central_counts, "bee_central"),
    by = "comparison_group"
  ) %>%
  full_join(
    make_wide(bee_nonoptic_counts, "bee_nonoptic"),
    by = "comparison_group"
  ) %>%
  full_join(
    make_wide(bee_main_counts, "bee_main"),
    by = "comparison_group"
  ) %>%
  full_join(
    make_wide(bee_nonoptic_main_counts, "bee_nonoptic_main"),
    by = "comparison_group"
  ) %>%
  mutate(
    present_in_both_central = (
      !is.na(fly_n) &
        !is.na(bee_central_n) &
        fly_n > 0 &
        bee_central_n > 0
    ),
    comparison_ready_min30 = (
      present_in_both_central &
        fly_n >= 30 &
        bee_central_n >= 30
    ),
    present_in_both_nonoptic = (
      !is.na(fly_n) &
        !is.na(bee_nonoptic_n) &
        fly_n > 0 &
        bee_nonoptic_n > 0
    ),
    comparison_ready_nonoptic_min30 = (
      present_in_both_nonoptic &
        fly_n >= 30 &
        bee_nonoptic_n >= 30
    ),
    comparison_group = as.character(comparison_group)
  ) %>%
  arrange(match(comparison_group, GROUP_LEVELS))

write.csv(
  wide_counts,
  file.path(TABLE_DIR, "cross_species_group_size_wide_v2.csv"),
  row.names = FALSE
)


# ---------------------------------------------------------------------
# 3. 保存分析清单
# ---------------------------------------------------------------------
manifest <- tibble(
  item = c(
    "fly_input",
    "bee_input",
    "fly_annotation_object",
    "bee_annotation_object",
    "bee_central_object",
    "bee_nonoptic_object",
    "bee_main_object",
    "bee_nonoptic_main_object",
    "frozen_cluster_source",
    "cluster_marker_source",
    "version_note"
  ),
  value = c(
    FLY_CONVERTED,
    BEE_CONVERTED,
    FLY_ANNOTATED_RDS,
    BEE_ANNOTATED_RDS,
    BEE_CENTRAL_RDS,
    BEE_NONOPTIC_RDS,
    BEE_MAIN_RDS,
    BEE_NONOPTIC_MAIN_RDS,
    BEE_SUB_CLUSTERS,
    BEE_CLUSTER_MARKERS,
    paste0(
      "Cluster structure frozen from 02.Bee_Cell_Annotation; ",
      "labels rebuilt with two-step annotation and brain-region layer."
    )
  )
)

write.csv(
  manifest,
  file.path(TABLE_DIR, "analysis_manifest_v2.csv"),
  row.names = FALSE
)



# ---------------------------------------------------------------------
# 4. 读取两个物种的对象，准备桑基图数据
# ---------------------------------------------------------------------
fly <- readRDS(FLY_ANNOTATED_RDS)
bee <- readRDS(BEE_NONOPTIC_MAIN_RDS)

fly_group_col <- "comparison_group"
bee_group_col <- "comparison_group"

stopifnot(fly_group_col %in% colnames(fly@meta.data))
stopifnot(bee_group_col %in% colnames(bee@meta.data))

fly_meta <- data.frame(
  species = "Drosophila",
  celltype = as.character(fly@meta.data[[fly_group_col]]),
  stringsAsFactors = FALSE
)

bee_meta <- data.frame(
  species = "Bee",
  celltype = as.character(bee@meta.data[[bee_group_col]]),
  stringsAsFactors = FALSE
)

sankey_meta <- rbind(fly_meta, bee_meta)

sankey_data <- sankey_meta %>%
  group_by(species, celltype) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(species) %>%
  mutate(prop = n / sum(n)) %>%
  ungroup()

unknown_celltypes <- setdiff(
  unique(sankey_data$celltype),
  names(GROUP_COLORS)
)
if (length(unknown_celltypes) > 0) {
  warning(
    "以下细胞类型不在 GROUP_COLORS 中，将被剔除：\n",
    paste(unknown_celltypes, collapse = ", ")
  )
}

sankey_data <- sankey_data %>%
  filter(celltype %in% names(GROUP_COLORS))

sankey_data$celltype <- factor(
  sankey_data$celltype,
  levels = rev(names(GROUP_COLORS))
)
sankey_data$species <- factor(
  sankey_data$species,
  levels = c("Bee", "Drosophila")
)


# ---------------------------------------------------------------------
# 5. 绘制并保存桑基图
# ---------------------------------------------------------------------
sankey_plot <- ggplot(
  as.data.frame(sankey_data),
  aes(
    x = species,
    y = prop,
    fill = celltype,
    stratum = celltype,
    alluvium = celltype
  )
) +
  geom_flow(
    width = 0.5,
    alpha = 0.4,
    knot.pos = 0,
    color = "white"
  ) +
  geom_col(width = 0.5, color = "white") +
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.05)),
    labels = scales::percent
  ) +
  scale_fill_manual(
    values = GROUP_COLORS,
    drop = FALSE
  ) +
  xlab("") +
  ylab("Cell proportion") +
  theme_classic() +
  theme(
    axis.text.x = element_text(
      angle = 75,
      hjust = 1,
      size = 14,
      face = "bold"
    ),
    axis.text.y = element_text(size = 12),
    axis.title.y = element_text(size = 14, face = "bold"),
    legend.text = element_text(size = 10),
    legend.title = element_text(size = 12),
    plot.margin = margin(t = 20, r = 10, b = 10, l = 10)
  )

ggsave(
  file.path(FIG_DIR, "Sankey_plot.pdf"),
  sankey_plot,
  width = 8,
  height = 6
)

cat("[summary] done\n")

# =====================================================================
# 06. 子集概览：四个分析集合的规模与分组构成
# 原 06_subset_overview.R
# ---------------------------------------------------------------------
# 本节展示蜜蜂四个分析集合的规模和分组构成。
# 四个集合按筛选由宽到严排列：
#   ALL                  全部蜜蜂细胞；
#   Non-optic            排除视叶和视网膜，保留脑区未知的细胞；
#   Non-optic + resolved 非视叶、分组已解析、置信度为 High 或 Medium；
#   Central + resolved   中央脑样、分组已解析、置信度为 High 或 Medium。
# =====================================================================

if (!exists("BEE_ANNOTATED_RDS")) {
  stop("请先执行本文件第 00 节（配置）")
}
if (!file.exists(BEE_ANNOTATED_RDS)) {
  stop("请先执行本文件第 03 节（蜜蜂注释）并生成注释对象。")
}

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
})

subset_figure_dir <- file.path(FIG_DIR, "subset_overview")
dir.create(
  subset_figure_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# ---------------------------------------------------------------------
# 1. 读取注释对象
# ---------------------------------------------------------------------
# 四个集合都从同一个对象的元数据推导，避免重复读取四个子集对象。
bee <- readRDS(BEE_ANNOTATED_RDS)
meta <- bee@meta.data


# ---------------------------------------------------------------------
# 2. 确定四个集合包含的细胞
# ---------------------------------------------------------------------
cells_all <- colnames(bee)

cells_nonoptic <- rownames(meta)[
  !meta$brain_region %in% c("optic_lobe", "retina")
]

# 后两个集合直接使用注释阶段已经写好的逻辑列。
cells_nonoptic_main <- rownames(meta)[meta$include_nonoptic_main]
cells_main <- rownames(meta)[meta$include_main_comparison]

set_keys <- c(
  "all",
  "nonoptic",
  "nonoptic_main",
  "main"
)
set_labels <- c(
  "ALL",
  "Non-optic",
  "Non-optic + resolved",
  "Central + resolved"
)

cells_by_set <- list(
  all = cells_all,
  nonoptic = cells_nonoptic,
  nonoptic_main = cells_nonoptic_main,
  main = cells_main
)

for (i in seq_along(set_keys)) {
  cat(
    sprintf(
      "[subset] %-20s %6d cells\n",
      set_labels[i],
      length(cells_by_set[[set_keys[i]]])
    )
  )
}


# ---------------------------------------------------------------------
# 3. 准备每套集合的细胞数
# ---------------------------------------------------------------------
set_cell_counts <- vapply(
  set_keys,
  function(set_key) {
    length(cells_by_set[[set_key]])
  },
  integer(1)
)

count_data <- data.frame(
  set = factor(set_labels, levels = set_labels),
  n_cells = as.integer(set_cell_counts),
  stringsAsFactors = FALSE
)
count_data$percent_of_all <- round(
  100 * count_data$n_cells / length(cells_all),
  1
)

write.csv(
  count_data,
  file.path(TABLE_DIR, "subset_overview_counts.csv"),
  row.names = FALSE
)


# ---------------------------------------------------------------------
# 4. 准备每套集合的分组构成
# ---------------------------------------------------------------------

group_levels_reversed <- rev(names(GROUP_COLORS))
composition_rows <- vector("list", length(set_keys))

for (i in seq_along(set_keys)) {
  cell_ids <- cells_by_set[[set_keys[i]]]

  group_vector <- factor(
    meta[cell_ids, "comparison_group"],
    levels = group_levels_reversed
  )
  group_table <- table(group_vector)

  composition_rows[[i]] <- data.frame(
    set = set_labels[i],
    group = names(group_table),
    n = as.integer(group_table),
    stringsAsFactors = FALSE
  )
}

composition_data <- do.call(rbind, composition_rows)
composition_data$pct <- 100 * composition_data$n /
  ave(composition_data$n, composition_data$set, FUN = sum)

composition_data$set <- factor(
  composition_data$set,
  levels = set_labels
)
composition_data$group <- factor(
  composition_data$group,
  levels = group_levels_reversed
)


# ---------------------------------------------------------------------
# 5. 准备 x 轴标签：四组组名 + 换行 + 细胞数
# ---------------------------------------------------------------------
# count_data 的第 1 列是因子 set，第 2 列是 n_cells。
# setNames() 用 set 标签做名字、n_cells 做值，保证顺序与因子水平一致。
set_cell_counts <- setNames(
  count_data$n_cells,
  as.character(count_data$set)
)

x_labels <- paste0(
  as.character(count_data$set),
  "\n",
  "cells number : ",
  format(count_data$n_cells, big.mark = ",")
)
names(x_labels) <- as.character(count_data$set)


# ---------------------------------------------------------------------
# 6. 绘制每套集合的分组构成（x 轴带细胞数）
# ---------------------------------------------------------------------

composition_plot <- ggplot(
  composition_data,
  aes(x = set, y = pct, fill = group)
) +
  geom_col(width = 0.5375) +
  scale_fill_manual(
    values = GROUP_COLORS,
    name = "comparison_group"
  ) +
  scale_x_discrete(labels = x_labels) +
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.02))
  ) +
  labs(
    title = "Group composition of the four cell sets (%)",
    x = NULL,
    y = "Percentage of cells"
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle = 0, hjust = 0.5)
  )

# ---------------------------------------------------------------------
# 7. 保存合并后的 PDF
# ---------------------------------------------------------------------
ggsave(
  file.path(FIG_DIR, "subset_overview_composition.pdf"),
  composition_plot,
  width = 11,       
  height = 5.5      
)
