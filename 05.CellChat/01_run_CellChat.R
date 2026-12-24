# =====================================================================
# 05.CellChat —— 第 1 步：为蜜蜂和果蝇分别推断细胞通讯，并生成跨物种对象
#
# 阅读顺序（从上往下就是执行顺序）：
#   1. 路径、输入文件、运行参数
#   2. 读入两个 Seurat 对象并整理成 CellChat 可用的形状
#   3. 用各自物种的基因重建 CellChatDB
#   4. 逐物种跑完整的 CellChat 推断
#   5. 取 7 个共有细胞类型，生成 merged 对象，供后面的比较分析使用
#
# 输出：
#   CellChatDB/  两个物种各自可用的配体-受体数据库
#   objects/     4 个单物种对象 + 1 个 merged 对象
#   tables/      建库统计、质控、通讯记录、通路汇总、中心性
# =====================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(CellChat)
  library(dplyr)
})

# ---------------------------------------------------------------------
# 1. 路径、输入文件与运行参数
# ---------------------------------------------------------------------

root <- "/data/home/shimw/SIBE/final_vision/05.CellChat"
input_dir <- "/data/home/shimw/SIBE/final_vision/02.Integration_and_Cell_Annotation/02.Bee_Cell_Annotation_NEW/results/rds"

# 配体-受体互作表（FlyPhoneDB2 V2A）属于输入资源，单独放在 inputs/ 下；
# 脚本生成的 CellChatDB/*.rds 留在 CellChatDB/，清理结果目录时不会连带删掉输入
dir_input <- file.path(root, "inputs")
dir_db <- file.path(root, "CellChatDB")
dir_obj <- file.path(root, "objects")
dir_tab <- file.path(root, "tables")
for (one_dir in c(dir_input, dir_db, dir_obj, dir_tab)) {
  dir.create(one_dir, recursive = TRUE, showWarnings = FALSE)
}

set.seed(1)
future::plan("sequential")

# 蜜蜂与果蝇的输入对象；统一用 comparison_group 这一列做细胞类型
input_files <- c(
  Honeybee = file.path(input_dir, "seudt_bee_nonoptic_main_v2.rds"),
  Drosophila = file.path(input_dir, "seudt_fly_annotated_v2.rds")
)
species_order <- c("Honeybee", "Drosophila")

# 两个物种共有、可以放在一起比较的 7 个细胞类型
shared_types <- c(
  "Cholinergic", "fru", "GABAergic", "Glia",
  "Kenyon", "Monoaminergic", "OPN"
)

# CellChat 的核心参数；后面所有推断都读这里，不要在各处写死
group_by <- "comparison_group"
prob_type <- "triMean"
use_population_size <- TRUE
use_distance <- FALSE
n_boot <- 1000
seed_use <- 1
min_cells <- 10
pathway_thresh <- 0.05

# 写 CSV 时自动建目录，避免路径不存在时报错
write_csv_safe <- function(data, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(data, path, row.names = FALSE, na = "")
}

# ---------------------------------------------------------------------
# 2. 小工具：修正 LR 键、整理 Seurat 对象、建库
# ---------------------------------------------------------------------

# CellChat 的内部数组用 interaction_name 作为第三维的名字，但 LRsig 表里
# 只有行名是可靠的，这里把行名同步回 interaction_name，避免后面按名字取不到。
fix_lr_keys <- function(cellchat) {
  if (identical(cellchat@options$mode, "merged")) {
    for (i in seq_along(cellchat@LR)) {
      if (!is.null(cellchat@LR[[i]]$LRsig)) {
        cellchat@LR[[i]]$LRsig$interaction_name <- rownames(cellchat@LR[[i]]$LRsig)
      }
    }
  } else if (!is.null(cellchat@LR$LRsig)) {
    cellchat@LR$LRsig$interaction_name <- rownames(cellchat@LR$LRsig)
  }
  cellchat
}

# 按 CellChatDB.human 的列结构，给当前物种的基因列表建一个空的基因信息表
make_gene_info <- function(genes, template) {
  genes <- unique(genes[!is.na(genes) & nzchar(genes)])
  gene_info <- as.data.frame(
    matrix(NA_character_, nrow = length(genes), ncol = ncol(template)),
    stringsAsFactors = FALSE
  )
  colnames(gene_info) <- colnames(template)
  gene_info$Symbol <- genes
  rownames(gene_info) <- genes
  gene_info
}

# 用物种实际表达的基因过滤配体-受体表，再套上 CellChat 的数据库外壳。
# complex 与 cofactor 两张子表清空：这两类条目依赖多亚基注释，过滤到基因层面后
# 保留会造成配体/受体名对不上，清空后 CellChat 只按 interaction 表推断。
build_cellchat_db <- function(interaction_csv, genes, output_rds) {
  interaction <- read.csv(interaction_csv, stringsAsFactors = FALSE, check.names = FALSE)

  required_cols <- c("interaction_name", "pathway_name", "ligand", "receptor")
  missing_cols <- setdiff(required_cols, colnames(interaction))
  if (length(missing_cols) > 0) {
    stop("配体-受体表缺少列: ", paste(missing_cols, collapse = ", "))
  }

  interaction <- interaction[interaction$ligand %in% genes & interaction$receptor %in% genes, , drop = FALSE]

  db <- CellChatDB.human
  db$interaction <- interaction
  db$complex <- db$complex[0, , drop = FALSE]
  db$cofactor <- db$cofactor[0, , drop = FALSE]
  db$geneInfo <- make_gene_info(genes, CellChatDB.human$geneInfo)
  saveRDS(db, output_rds)

  # 返回一行建库统计，最后汇总成 database_summary.csv
  data.frame(
    n_genes = length(unique(genes)),
    n_interactions = nrow(interaction),
    n_pathways = length(unique(interaction$pathway_name)),
    n_ligands = length(unique(interaction$ligand)),
    n_receptors = length(unique(interaction$receptor)),
    pct_other = 100 * mean(interaction$pathway_name == "Other"),
    stringsAsFactors = FALSE
  )
}

# ---------------------------------------------------------------------
# 3. 读入两个 Seurat 对象并整理
# ---------------------------------------------------------------------

seurat_list <- list()
for (species in species_order) {
  message("读取 ", species, " 对象 ...")
  object <- readRDS(input_files[[species]])

  # 只保留 RNA assay，并把按样本分开的层合并成一层
  DefaultAssay(object) <- "RNA"
  object <- JoinLayers(object)

  # 去掉细胞类型为空的细胞，并删掉因此空出来的水平
  cell_group <- as.character(object@meta.data[[group_by]])
  keep_cells <- !is.na(cell_group) & nzchar(cell_group)
  object <- subset(object, cells = colnames(object)[keep_cells])
  object@meta.data[[group_by]] <- droplevels(factor(as.character(object@meta.data[[group_by]])))

  # CellChat 需要样本列（这里就是原始的 orig.ident）
  object$samples <- factor(as.character(object$orig.ident))

  object <- NormalizeData(object, normalization.method = "LogNormalize",
                          scale.factor = 10000, verbose = FALSE)

  message(species, ": ", ncol(object), " 个细胞, ",
          nlevels(object@meta.data[[group_by]]), " 个细胞类型, ", nrow(object), " 个基因")
  seurat_list[[species]] <- object
}

# ---------------------------------------------------------------------
# 4. 用物种自己的基因重建 CellChatDB
# ---------------------------------------------------------------------

db_summary_list <- list()
for (species in species_order) {
  message("为 ", species, " 重建配体-受体数据库 ...")
  species_genes <- unique(toupper(trimws(rownames(seurat_list[[species]]))))
  input_csv <- file.path(dir_input, paste0("interaction_input_CellChatDB_", species, "_full.csv"))
  output_rds <- file.path(dir_db, paste0("CellChatDB_", species, "_V2A_full.rds"))

  # 输入表是静态资源，没有任何脚本会重新生成它；缺了就明确报错
  if (!file.exists(input_csv)) {
    stop("找不到配体-受体互作表：", input_csv,
         "\n该文件是输入资源（FlyPhoneDB2 V2A 注释），可从 cleanedup_version/05.CellChat/CellChatDB/ 拷回。")
  }

  one_summary <- build_cellchat_db(input_csv, species_genes, output_rds)
  one_summary <- data.frame(species = species, one_summary, stringsAsFactors = FALSE)
  db_summary_list[[species]] <- one_summary
}
database_summary <- do.call(rbind, db_summary_list)
write_csv_safe(database_summary, file.path(dir_tab, "database_summary.csv"))

# ---------------------------------------------------------------------
# 5. 逐物种跑 CellChat
# ---------------------------------------------------------------------

# 把空通路名统一成 "Other"；这是全文区分"有注释通路"和"仅统计显著"的关键。
normalise_pathway <- function(pathway_name) {
  pathway_name[is.na(pathway_name) | !nzchar(pathway_name)] <- "Other"
  pathway_name
}

# 取显著通讯记录（p < 0.05），并把通路名规范化
communication_table <- function(cellchat) {
  communication <- subsetCommunication(cellchat, thresh = pathway_thresh)
  communication$pathway_name <- normalise_pathway(communication$pathway_name)
  communication
}

# 每个细胞类型的细胞数，用于按每 1000 个细胞归一化
cell_size_table <- function(cellchat) {
  sizes <- as.data.frame(table(cellchat@idents), stringsAsFactors = FALSE)
  colnames(sizes) <- c("celltype", "n_cells")
  sizes$celltype <- as.character(sizes$celltype)
  sizes
}

# 按通路汇总显著记录：条数、LR 数、细胞对数、总概率，并给出每千细胞概率
pathway_table <- function(cellchat, species) {
  communication <- communication_table(cellchat)
  sizes <- cell_size_table(cellchat)
  total_cells <- sum(sizes$n_cells)

  communication$cell_pair <- paste(communication$source, communication$target, sep = " -> ")

  rows <- list()
  pathway_names <- unique(communication$pathway_name)
  for (one_pathway in pathway_names) {
    sub_table <- communication[communication$pathway_name == one_pathway, ]
    # 列顺序沿用旧版输出，方便与历史结果逐列对照
    rows[[one_pathway]] <- data.frame(
      species = species,
      n_cells = total_cells,
      pct_records = 100 * nrow(sub_table) / nrow(communication),
      total_prob_per_1k_cells = sum(sub_table$prob, na.rm = TRUE) / total_cells * 1000,
      annotated = one_pathway != "Other",
      pathway_name = one_pathway,
      n_records = nrow(sub_table),
      n_lr_pairs = length(unique(sub_table$interaction_name_2)),
      n_cell_pairs = length(unique(sub_table$cell_pair)),
      n_sources = length(unique(sub_table$source)),
      n_targets = length(unique(sub_table$target)),
      total_prob = sum(sub_table$prob, na.rm = TRUE),
      max_prob = max(sub_table$prob, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  }

  result <- do.call(rbind, rows)
  result <- result[order(-result$annotated, -result$n_records), ]
  rownames(result) <- NULL
  result
}

# 每个通路的网络中心性指标摊平成一张长表
centrality_table <- function(cellchat, species) {
  metric_names <- c("outdeg", "indeg", "hub", "authority", "eigen",
                    "page_rank", "betweenness", "flowbet", "info")

  rows <- list()
  for (one_pathway in names(cellchat@netP$centr)) {
    centrality <- cellchat@netP$centr[[one_pathway]]
    one_row <- data.frame(
      species = species,
      pathway_name = one_pathway,
      celltype = names(centrality$outdeg),
      stringsAsFactors = FALSE
    )
    for (metric in metric_names) {
      one_row[[metric]] <- as.numeric(centrality[[metric]])
    }
    rows[[one_pathway]] <- one_row
  }
  do.call(rbind, rows)
}

diagnostics_list <- list()
for (species in species_order) {
  message("运行 ", species, " 的 CellChat ...")
  object <- seurat_list[[species]]

  db_file <- file.path(dir_db, paste0("CellChatDB_", species, "_V2A_full.rds"))
  cellchat <- createCellChat(object = object, group.by = group_by, assay = "RNA")
  cellchat@DB <- readRDS(db_file)

  # 标准的 CellChat 流水线：先算过表达基因/互作，再算通讯概率
  cellchat <- subsetData(cellchat)
  cellchat <- identifyOverExpressedGenes(cellchat)
  cellchat <- identifyOverExpressedInteractions(cellchat)
  cellchat <- computeCommunProb(
    cellchat,
    type = prob_type,
    population.size = use_population_size,
    distance.use = use_distance,
    nboot = n_boot,
    seed.use = seed_use
  )
  cellchat <- filterCommunication(cellchat, min.cells = min_cells)
  cellchat <- computeCommunProbPathway(cellchat, thresh = pathway_thresh)
  cellchat <- aggregateNet(cellchat)
  cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")
  cellchat <- fix_lr_keys(cellchat)

  saveRDS(cellchat, file.path(dir_obj, paste0("cellchat_", species, ".rds")))

  # 五张单物种表：显著通讯记录、互作条数、互作强度、通路汇总、中心性
  communication <- communication_table(cellchat)
  write_csv_safe(communication, file.path(dir_tab, paste0(species, "_communications.csv")))
  write_csv_safe(as.data.frame(as.table(cellchat@net$count)),
                 file.path(dir_tab, paste0(species, "_net_count.csv")))
  write_csv_safe(as.data.frame(as.table(cellchat@net$weight)),
                 file.path(dir_tab, paste0(species, "_net_weight.csv")))
  write_csv_safe(pathway_table(cellchat, species),
                 file.path(dir_tab, paste0(species, "_pathway_summary.csv")))
  write_csv_safe(centrality_table(cellchat, species),
                 file.path(dir_tab, paste0(species, "_centrality.csv")))

  # 一行质控：细胞数、显著记录数、注释比例、LR 键错配数
  sizes <- cell_size_table(cellchat)
  lr_keys <- dimnames(cellchat@net$prob)[[3]]
  diagnostics_list[[species]] <- data.frame(
    species = species,
    n_cells = ncol(cellchat@data),
    n_celltypes = nlevels(cellchat@idents),
    n_significant_records = nrow(communication),
    n_significant_lr = length(unique(communication$interaction_name_2)),
    n_annotated_pathways = length(unique(communication$pathway_name[communication$pathway_name != "Other"])),
    annotated_record_pct = 100 * mean(communication$pathway_name != "Other"),
    n_cells_retained = sum(sizes$n_cells),
    lr_key_mismatch = sum(!lr_keys %in% as.character(cellchat@LR$LRsig$interaction_name)),
    stringsAsFactors = FALSE
  )
}
diagnostics <- do.call(rbind, diagnostics_list)
write_csv_safe(diagnostics, file.path(dir_tab, "object_diagnostics.csv"))

# ---------------------------------------------------------------------
# 6. 取 7 个共有细胞类型，生成 shared7 与 merged 对象
# ---------------------------------------------------------------------

message("合并 7 个共有细胞类型 ...")
bee <- readRDS(file.path(dir_obj, "cellchat_Honeybee.rds"))
fly <- readRDS(file.path(dir_obj, "cellchat_Drosophila.rds"))

available_shared <- Reduce(intersect, list(shared_types, levels(bee@idents), levels(fly@idents)))
if (length(available_shared) < 2) {
  stop("两个物种的共有细胞类型少于 2 个，无法比较。")
}

bee_shared <- subsetCellChat(bee, idents.use = available_shared)
fly_shared <- subsetCellChat(fly, idents.use = available_shared)
bee_shared <- netAnalysis_computeCentrality(bee_shared, slot.name = "netP")
fly_shared <- netAnalysis_computeCentrality(fly_shared, slot.name = "netP")
saveRDS(bee_shared, file.path(dir_obj, "cellchat_Honeybee_shared7.rds"))
saveRDS(fly_shared, file.path(dir_obj, "cellchat_Drosophila_shared7.rds"))

merged <- mergeCellChat(
  list(bee_shared, fly_shared),
  add.names = c("Honeybee", "Drosophila"),
  cell.prefix = TRUE
)
merged <- fix_lr_keys(merged)
saveRDS(merged, file.path(dir_obj, "cellchat_merged_shared7.rds"))

# 两个物种的显著记录纵向合并，第 04 步画通路图时直接读这张表
bee_communication <- communication_table(bee_shared)
bee_communication <- data.frame(species = "Honeybee", bee_communication, stringsAsFactors = FALSE)
fly_communication <- communication_table(fly_shared)
fly_communication <- data.frame(species = "Drosophila", fly_communication, stringsAsFactors = FALSE)
shared_communication <- rbind(bee_communication, fly_communication)
write_csv_safe(shared_communication, file.path(dir_tab, "shared7_communications.csv"))

# 共有群各自的细胞数
bee_sizes <- cell_size_table(bee_shared)
bee_sizes <- data.frame(species = "Honeybee", bee_sizes, stringsAsFactors = FALSE)
fly_sizes <- cell_size_table(fly_shared)
fly_sizes <- data.frame(species = "Drosophila", fly_sizes, stringsAsFactors = FALSE)
shared_sizes <- rbind(bee_sizes, fly_sizes)
write_csv_safe(shared_sizes, file.path(dir_tab, "shared7_celltype_counts.csv"))

# merged 对象的质控：细胞数、LR 库行数、键错配数
merged_rows <- list()
for (i in seq_along(merged@LR)) {
  dataset <- names(merged@LR)[i]
  keys <- dimnames(merged@net[[i]]$prob)[[3]]
  merged_rows[[dataset]] <- data.frame(
    dataset = dataset,
    n_cells = sum(shared_sizes$n_cells[shared_sizes$species == dataset]),
    n_lr_database_rows = nrow(merged@LR[[i]]$LRsig),
    lr_key_mismatch = sum(!keys %in% as.character(merged@LR[[i]]$LRsig$interaction_name)),
    stringsAsFactors = FALSE
  )
}
merged_qc <- do.call(rbind, merged_rows)
write_csv_safe(merged_qc, file.path(dir_tab, "merged_shared7_qc.csv"))

# 把本次运行参数记录下来，方便复现
parameter_table <- data.frame(
  parameter = c("group_by", "computeCommunProb.type", "population.size", "distance.use",
                "nboot", "seed.use", "filterCommunication.min.cells",
                "computeCommunProbPathway.thresh", "shared_celltypes"),
  value = c(group_by, prob_type, use_population_size, use_distance, n_boot, seed_use,
            min_cells, pathway_thresh, paste(available_shared, collapse = "; ")),
  stringsAsFactors = FALSE
)
write_csv_safe(parameter_table, file.path(dir_tab, "analysis_parameters.csv"))

message("CellChat 对象已写入 ", dir_obj)
