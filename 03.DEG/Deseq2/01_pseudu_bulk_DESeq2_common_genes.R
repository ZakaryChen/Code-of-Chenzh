library(Seurat)
library(dplyr)
library(tibble)
library(Matrix)
library(DESeq2)

# =========================================================
# 1. 参数设置
# =========================================================

seudt_bee <- readRDS(
  "~/SIBE/final_vision/02.Integration_and_Cell_Annotation/02.Bee_Cell_Annotation_NEW/results/rds/seudt_bee_nonoptic_main_v2.rds"
)
seudt_fly <- readRDS(
  "~/SIBE/final_vision/02.Integration_and_Cell_Annotation/02.Bee_Cell_Annotation_NEW/results/rds/seudt_fly_annotated_v2.rds"
)

DefaultAssay(seudt_bee) <- "RNA"
DefaultAssay(seudt_fly) <- "RNA"

# 仅保留两个物种共同的基因
common_genes <- intersect(rownames(seudt_bee), rownames(seudt_fly))
if (length(common_genes) == 0) {
  stop("蜜蜂和果蝇对象没有共同基因。")
}

seudt_bee <- subset(seudt_bee, features = common_genes)
seudt_fly <- subset(seudt_fly, features = common_genes)

seurat_obj <- merge(
  seudt_fly,
  y = seudt_bee,
  add.cell.ids = c("Drosophila", "Honeybee"),
  project = "fly_bee_common_genes"
)

DefaultAssay(seurat_obj) <- "RNA"
seurat_obj <- JoinLayers(seurat_obj, assay = "RNA")

# 两个对象已统一到 comparison_group，参考脚本按 celltype_major 分组
seurat_obj$celltype_major <- as.character(seurat_obj$comparison_group)

species_levels <- c("Drosophila", "Honeybee")
remove_cells <- c("Poxn", "Neuropeptidergic", "Unannotated")
min_cells <- 20

outdir <- path.expand(
  "~/SIBE/final_vision/03.DEG/Deseq2/01_output_basic"
)
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

writeLines(
  common_genes,
  file.path(outdir, "common_genes_used.txt")
)

celltypes <- setdiff(
  unique(as.character(seurat_obj$celltype_major)),
  remove_cells
)
celltypes <- celltypes[!is.na(celltypes)]

# =========================================================
# 2. 样本信息检查
# =========================================================

sample_meta_all <- seurat_obj@meta.data %>%
  dplyr::group_by(orig.ident) %>%
  dplyr::summarise(
    n_species = dplyr::n_distinct(Species),
    Species = as.character(Species[1]),
    n_cells_total = dplyr::n(),
    .groups = "drop"
  )

if (any(sample_meta_all$n_species != 1)) {
  stop("同一个 orig.ident 对应多个 Species。")
}

if (!all(sample_meta_all$Species %in% species_levels)) {
  stop("Species 名称与 species_levels 不一致。")
}

write.csv(
  sample_meta_all,
  file.path(outdir, "sample_metadata_check.csv"),
  row.names = FALSE
)

# =========================================================
# 3. 按细胞类型进行 pseudobulk DESeq2
# =========================================================

all_results <- list()
sample_qc_list <- list()

for (ct in celltypes) {
  
  message("\nProcessing cell type: ", ct)
  
  # 提取当前细胞类型
  cells_use <- colnames(seurat_obj)[
    !is.na(seurat_obj$celltype_major) &
      seurat_obj$celltype_major == ct
  ]
  
  seurat_temp <- subset(seurat_obj, cells = cells_use)
  
  # 统计各样本的细胞数
  sample_meta <- seurat_temp@meta.data %>%
    dplyr::count(orig.ident, Species, name = "n_cells")
  
  sample_qc_list[[ct]] <- sample_meta %>%
    dplyr::mutate(cell_type = ct)
  
  # 仅保留该细胞类型中至少有 min_cells 个细胞的样本
  keep_samples <- sample_meta %>%
    dplyr::filter(n_cells >= min_cells) %>%
    dplyr::pull(orig.ident)
  
  if (length(keep_samples) == 0) {
    message("跳过：没有样本达到最小细胞数要求")
    next
  }
  
  seurat_temp <- subset(
    seurat_temp,
    cells = colnames(seurat_temp)[
      seurat_temp$orig.ident %in% keep_samples
    ]
  )
  
  # 为每个原始样本建立不含下划线的临时 ID
  sample_map <- seurat_temp@meta.data %>%
    dplyr::select(orig.ident, Species) %>%
    dplyr::distinct()
  
  sample_map$sample_id_pb <- paste0(
    "sample", seq_len(nrow(sample_map))
  )
  
  seurat_temp$sample_id_pb <- sample_map$sample_id_pb[
    match(
      as.character(seurat_temp$orig.ident),
      sample_map$orig.ident
    )
  ]
  
  # 按临时 ID 汇总原始 counts
  pb_counts <- AggregateExpression(
    seurat_temp,
    assays = "RNA",
    group.by = "sample_id_pb",
    return.seurat = FALSE,
    verbose = FALSE
  )$RNA
  
  # 按 pseudobulk counts 列顺序匹配物种信息
  meta_data <- sample_map[
    match(colnames(pb_counts), sample_map$sample_id_pb),
    ,
    drop = FALSE
  ]
  
  rownames(meta_data) <- colnames(pb_counts)
  
  # DESeq2 的样本信息仅保留 Species
  meta_data <- meta_data[, "Species", drop = FALSE]
  
  # 每个物种至少需要两个样本
  species_n <- table(
    factor(meta_data$Species, levels = species_levels)
  )
  print(species_n)
  
  if (any(species_n < 2)) {
    message("跳过：至少一个物种不足 2 个样本")
    next
  }
  
  meta_data$Species <- factor(
    meta_data$Species,
    levels = species_levels
  )
  
  # 过滤低表达基因
  keep_genes <- Matrix::rowSums(pb_counts >= 10) >= 2
  pb_counts <- pb_counts[keep_genes, , drop = FALSE]
  
  if (nrow(pb_counts) == 0) {
    message("跳过：过滤后没有可分析基因")
    next
  }
  
  # 转换为整数原始 counts
  pb_counts <- round(as.matrix(pb_counts))
  storage.mode(pb_counts) <- "integer"
  
  # DESeq2 差异分析
  dds <- DESeqDataSetFromMatrix(
    countData = pb_counts,
    colData = meta_data,
    design = ~ Species
  )
  
  dds <- DESeq(dds, quiet = TRUE)
  
  # Honeybee vs Drosophila
  # 正 log2FC 表示蜜蜂表达更高
  res <- results(
    dds,
    contrast = c("Species", "Honeybee", "Drosophila"),
    alpha = 0.05
  )
  
  res_df <- as.data.frame(res) %>%
    tibble::rownames_to_column("Gene") %>%
    dplyr::mutate(
      Cell_type = ct,
      Comparison = "Honeybee_vs_Drosophila",
      Label = dplyr::case_when(
        !is.na(padj) & padj < 0.05 &
          log2FoldChange > 1 ~ "Up",
        !is.na(padj) & padj < 0.05 &
          log2FoldChange < -1 ~ "Down",
        TRUE ~ "Not"
      )
    )
  
  # 保存当前细胞类型结果
  ct_dir <- file.path(outdir, make.names(ct))
  dir.create(ct_dir, recursive = TRUE, showWarnings = FALSE)
  
  write.table(
    res_df,
    file.path(ct_dir, "DESeq2_pseudobulk_all.txt"),
    sep = "\t", row.names = FALSE, quote = FALSE
  )
  
  write.table(
    dplyr::filter(res_df, Label == "Up"),
    file.path(ct_dir, "DESeq2_pseudobulk_up.txt"),
    sep = "\t", row.names = FALSE, quote = FALSE
  )
  
  write.table(
    dplyr::filter(res_df, Label == "Down"),
    file.path(ct_dir, "DESeq2_pseudobulk_down.txt"),
    sep = "\t", row.names = FALSE, quote = FALSE
  )
  
  saveRDS(
    dds,
    file.path(ct_dir, "DESeq2_dds.rds")
  )
  
  all_results[[ct]] <- res_df
  
  message(
    "Finished: ", ct,
    " | Up (Honeybee higher) = ", sum(res_df$Label == "Up"),
    " | Down (Drosophila higher) = ", sum(res_df$Label == "Down")
  )
}

# =========================================================
# 4. 汇总结果及样本 QC
# =========================================================

if (length(all_results) > 0) {
  
  all_deg <- dplyr::bind_rows(all_results)
  
  write.table(
    all_deg,
    file.path(outdir, "All_celltypes_DESeq2_pseudobulk.txt"),
    sep = "\t", row.names = FALSE, quote = FALSE
  )
  
  deg_summary <- all_deg %>%
    dplyr::group_by(Cell_type) %>%
    dplyr::summarise(
      Up = sum(Label == "Up"),
      Down = sum(Label == "Down"),
      Total_DEG = Up + Down,
      .groups = "drop"
    )
  
  write.csv(
    deg_summary,
    file.path(outdir, "DESeq2_pseudobulk_DEG_summary.csv"),
    row.names = FALSE
  )
}

if (length(sample_qc_list) > 0) {
  write.csv(
    dplyr::bind_rows(sample_qc_list),
    file.path(outdir, "celltype_sample_cell_counts.csv"),
    row.names = FALSE
  )
}
