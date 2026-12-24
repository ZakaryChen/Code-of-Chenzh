# =====================================================================
# GSEA：GO（仅 BP）→ KEGG
#
# 输入：共同基因 pseudobulk DESeq2 结果
#   final_vision/03.DEG/Deseq2/
#     01_output_basic/All_celltypes_DESeq2_pseudobulk.txt
#
# 排序基因：每个细胞类型中实际参与 DESeq2 分析的全部基因
# 排序指标：DESeq2 Wald stat
# 物种注释：Drosophila melanogaster / org.Dm.eg.db
#
# 显著阈值（严格版）：同时满足 |NES| >= 1、nominal p < 0.05、BH FDR <= 0.25，
#   直接应用在汇总表与 NES 矩阵的输出处（per-celltype 明细仍保存全部被检验基因集）
#
# 输出：final_vision/04.Enrich/Deseq2_Enrich_strict/02/
# =====================================================================

suppressPackageStartupMessages({
  library(BiocParallel)
  library(clusterProfiler)
  library(org.Dm.eg.db)
  library(AnnotationDbi)
  library(data.table)
  library(dplyr)
  library(stringr)
  library(tidyr)
  library(tibble)
})

BiocParallel::register(BiocParallel::SerialParam(), default = TRUE)
options(mc.cores = 1)

# =========================================================
# 1. 路径与参数
# =========================================================

root_dir <- path.expand(
  "~/SIBE/final_vision/04.Enrich/Deseq2_Enrich_strict"
)
input_file <- path.expand(
  paste0(
    "~/SIBE/final_vision/03.DEG/Deseq2/",
    "01_output_basic/",
    "All_celltypes_DESeq2_pseudobulk.txt"
  )
)
kegg_cache_dir <- file.path(root_dir, "KEGGdb")
gsea_root <- file.path(root_dir, "02")
dir.create(gsea_root, recursive = TRUE, showWarnings = FALSE)

padj_cutoff <- 0.05
fdr_cutoff <- 0.25
nes_cutoff <- 1
padj_method <- "BH"
key_type <- "SYMBOL"
min_set_size <- 10
max_set_size <- 500
gsea_seed <- 1234
collections <- c("GO_BP", "KEGG")

set.seed(gsea_seed)

# =========================================================
# 2. 基因符号标准化
# =========================================================

valid_symbols <- AnnotationDbi::keys(
  org.Dm.eg.db,
  keytype = key_type
)

symbol_map <- data.frame(
  upper = toupper(valid_symbols),
  SYMBOL = valid_symbols,
  stringsAsFactors = FALSE
) %>%
  dplyr::group_by(upper) %>%
  dplyr::filter(dplyr::n() == 1) %>%
  dplyr::ungroup()

map_symbols <- function(x) {
  x <- str_trim(as.character(x))
  symbol_map$SYMBOL[match(toupper(x), symbol_map$upper)]
}

# =========================================================
# 3. 读取 DESeq2 结果
# =========================================================

all_deg <- fread(
  input_file,
  sep = "\t",
  header = TRUE,
  data.table = FALSE,
  check.names = FALSE
)

required_cols <- c("Gene", "stat", "Cell_type")
if (!all(required_cols %in% colnames(all_deg))) {
  stop("输入文件缺少列：",
       paste(setdiff(required_cols, colnames(all_deg)), collapse = ", "))
}

all_deg <- all_deg %>%
  dplyr::mutate(stat = as.numeric(stat))

preferred_celltypes <- c(
  "Cholinergic", "fru", "GABAergic", "Glia",
  "Kenyon", "Monoaminergic", "OPN"
)
observed_celltypes <- unique(as.character(all_deg$Cell_type))
cell_types <- preferred_celltypes[preferred_celltypes %in% observed_celltypes]
if (!setequal(cell_types, observed_celltypes)) {
  cell_types <- observed_celltypes
}

# =========================================================
# 4. KEGG(dme) 基因集：使用参考目录缓存
# =========================================================

kegg_term2gene_file <- file.path(
  kegg_cache_dir,
  "KEGG_dme_term2gene.csv"
)
kegg_term2name_file <- file.path(
  kegg_cache_dir,
  "KEGG_dme_term2name.csv"
)
if (!file.exists(kegg_term2gene_file) || !file.exists(kegg_term2name_file)) {
  stop("缺少 KEGG 本地缓存：", kegg_cache_dir)
}

kegg_terms <- list(
  term2gene = read.csv(kegg_term2gene_file, stringsAsFactors = FALSE),
  term2name = read.csv(kegg_term2name_file, stringsAsFactors = FALSE)
)

extra_name_file <- file.path(kegg_cache_dir, "KEGG_dme_name_extra.csv")
if (file.exists(extra_name_file)) {
  extra <- read.csv(extra_name_file, stringsAsFactors = FALSE)
  hit <- match(kegg_terms$term2name$term, extra$term)
  fill <- !is.na(hit) &
    (kegg_terms$term2name$name == kegg_terms$term2name$term)
  kegg_terms$term2name$name[fill] <- extra$name[hit[fill]]
}

message("细胞类型：", paste(cell_types, collapse = ", "))
message("KEGG 通路数：", length(unique(kegg_terms$term2gene$term)))

# =========================================================
# 5. 工具函数
# =========================================================

save_result <- function(obj, df, dir_out, tag) {
  dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)
  saveRDS(obj, file.path(dir_out, paste0(tag, ".rds")))
  write.csv(
    df,
    file.path(dir_out, paste0(tag, ".csv")),
    row.names = FALSE
  )
}

record_summary <- function(res_df, ct, coll, n_rank) {
  if (is.null(res_df) || nrow(res_df) == 0) {
    return(NULL)
  }
  data.frame(
    CellType = ct,
    Collection = coll,
    RankedGeneN = n_rank,
    TestedSets = nrow(res_df),
    SigSets_p05 = sum(res_df$pvalue < padj_cutoff, na.rm = TRUE),
    SigSets_padj05 = sum(res_df$p.adjust < padj_cutoff, na.rm = TRUE),
    SigSets_strict = sum(
      res_df$pvalue < padj_cutoff &
        res_df$p.adjust <= fdr_cutoff &
        abs(res_df$NES) >= nes_cutoff,
      na.rm = TRUE
    ),
    stringsAsFactors = FALSE
  )
}

# 严格显著：|NES| >= 1、nominal p < 0.05、BH FDR <= 0.25 同时满足
strict_sig <- function(df) {
  df %>%
    dplyr::filter(
      pvalue < padj_cutoff,
      p.adjust <= fdr_cutoff,
      abs(NES) >= nes_cutoff
    )
}

# =========================================================
# 6. 按细胞类型运行 GO → KEGG GSEA
# =========================================================

all_results <- list()
summary_records <- list()

for (ct in cell_types) {
  message("\n==================== GSEA | ", ct, " ====================")

  # 背景：该细胞类型实际参与 DESeq2 的全部基因
  ct_bg <- all_deg %>%
    dplyr::filter(Cell_type == ct) %>%
    dplyr::mutate(SYMBOL = map_symbols(Gene)) %>%
    dplyr::filter(!is.na(SYMBOL), SYMBOL != "")

  # 排序：全部检测基因，按绝对 stat 去重，再按 stat 降序
  ct_rank_df <- ct_bg %>%
    dplyr::filter(is.finite(stat)) %>%
    dplyr::arrange(dplyr::desc(abs(stat))) %>%
    dplyr::distinct(SYMBOL, .keep_all = TRUE) %>%
    dplyr::arrange(dplyr::desc(stat))

  rank_vec <- setNames(ct_rank_df$stat, ct_rank_df$SYMBOL)
  message(
    "背景基因：", length(unique(ct_bg$SYMBOL)),
    " | 排序基因：", length(rank_vec)
  )

  entrez_map <- bitr(
    names(rank_vec),
    fromType = "SYMBOL",
    toType = "ENTREZID",
    OrgDb = org.Dm.eg.db
  )

  rank_entrez <- rank_vec[entrez_map$SYMBOL]
  names(rank_entrez) <- entrez_map$ENTREZID
  rank_entrez <- sort(
    rank_entrez[!duplicated(names(rank_entrez))],
    decreasing = TRUE
  )

  for (coll in collections) {
    message("  -- ", coll)
    out_dir <- file.path(gsea_root, coll, make.names(ct))

    res <- tryCatch({
      if (coll == "KEGG") {
        GSEA(
          geneList = rank_entrez,
          TERM2GENE = kegg_terms$term2gene,
          TERM2NAME = kegg_terms$term2name,
          minGSSize = min_set_size,
          maxGSSize = max_set_size,
          pvalueCutoff = 1,
          pAdjustMethod = padj_method,
          eps = 0,
          seed = TRUE,
          verbose = FALSE,
          BPPARAM = BiocParallel::SerialParam()
        )
      } else {
        gseGO(
          geneList = rank_vec,
          OrgDb = org.Dm.eg.db,
          keyType = key_type,
          ont = sub("GO_", "", coll),
          minGSSize = min_set_size,
          maxGSSize = max_set_size,
          pvalueCutoff = 1,
          pAdjustMethod = padj_method,
          eps = 0,
          seed = TRUE,
          verbose = FALSE,
          BPPARAM = BiocParallel::SerialParam()
        )
      }
    }, error = function(e) {
      message("     跳过（", conditionMessage(e), "）")
      NULL
    })

    if (is.null(res)) next

    res <- tryCatch(
      setReadable(
        res,
        OrgDb = org.Dm.eg.db,
        keyType = "ENTREZID"
      ),
      error = function(e) res
    )

    res_df <- as.data.frame(res)
    if (nrow(res_df) == 0) next

    res_df <- res_df %>%
      dplyr::arrange(pvalue)
    res_df$CellType <- ct
    res_df$Collection <- coll
    res_df$RankedGeneN <- length(rank_vec)

    save_result(
      res,
      res_df,
      out_dir,
      paste0("GSEA_", coll, "_", make.names(ct))
    )

    if (any(
      res_df$pvalue < padj_cutoff &
        res_df$p.adjust <= fdr_cutoff &
        abs(res_df$NES) >= nes_cutoff,
      na.rm = TRUE
    )) {
      all_results[[paste(coll, ct, sep = "__")]] <- strict_sig(res_df)
    }

    summary_records[[length(summary_records) + 1]] <-
      record_summary(res_df, ct, coll, length(rank_vec))
  }
}

# =========================================================
# 7. 汇总显著结果与 NES 矩阵
# =========================================================

if (length(all_results) > 0) {
  sig_all <- dplyr::bind_rows(all_results)
  write.csv(
    sig_all,
    file.path(gsea_root, "ALL_GSEA_significant_summary.csv"),
    row.names = FALSE
  )

  for (coll in collections) {
    sub <- sig_all %>%
      dplyr::filter(Collection == coll)
    if (nrow(sub) == 0) next

    nes_mat <- sub %>%
      dplyr::mutate(
        Term = ifelse(
          is.na(Description) | Description == "",
          ID,
          Description
        )
      ) %>%
      dplyr::select(Term, CellType, NES) %>%
      tidyr::pivot_wider(
        names_from = CellType,
        values_from = NES,
        values_fn = function(x) mean(x, na.rm = TRUE)
      ) %>%
      tibble::column_to_rownames("Term")

    write.csv(
      nes_mat,
      file.path(gsea_root, paste0("NES_matrix_", coll, ".csv")),
      row.names = TRUE
    )
  }
}

if (length(summary_records) > 0) {
  write.csv(
    dplyr::bind_rows(summary_records),
    file.path(gsea_root, "ALL_GSEA_diagnostics.csv"),
    row.names = FALSE
  )
}

message("\nGSEA 全部完成：", gsea_root)
