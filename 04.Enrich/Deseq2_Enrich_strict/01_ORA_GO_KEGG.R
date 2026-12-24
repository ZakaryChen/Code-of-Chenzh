# =====================================================================
# ORA：GO（仅 BP）→ KEGG
#
# 输入：共同基因 pseudobulk DESeq2 结果
#   final_vision/03.DEG/Deseq2/
#     01_output_basic/All_celltypes_DESeq2_pseudobulk.txt
#
# 背景基因：每个细胞类型中实际参与 DESeq2 分析的全部基因
# 差异基因：padj < 0.05 且 |log2FC| > 1
# 物种注释：Drosophila melanogaster / org.Dm.eg.db
#
# 显著阈值（ORA 保持原版）：nominal p < 0.05（BH 校正后的 p.adjust 一并输出，
#   供 04 绘图把点大小/填充改映射为 FDR 使用，不作为额外筛选条件）
#
# 输出：final_vision/04.Enrich/Deseq2_Enrich_strict/01/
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
go_root <- file.path(root_dir, "01", "GO")
kegg_root <- file.path(root_dir, "01", "KEGG")
dir.create(go_root, recursive = TRUE, showWarnings = FALSE)
dir.create(kegg_root, recursive = TRUE, showWarnings = FALSE)

padj_cutoff <- 0.05
lfc_cutoff <- 1
padj_method <- "BH"
key_type <- "SYMBOL"
min_genes <- 5
max_set_size <- 500
ontologies <- c("BP")
directions <- c("up", "down")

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

map_symbols_unique <- function(x) {
  mapped <- map_symbols(x)
  unique(mapped[!is.na(mapped) & mapped != ""])
}

# =========================================================
# 3. 读取 DESeq2 结果并建立细胞类型特异背景
# =========================================================

all_deg <- fread(
  input_file,
  sep = "\t",
  header = TRUE,
  data.table = FALSE,
  check.names = FALSE
)

required_cols <- c("Gene", "log2FoldChange", "padj", "Cell_type", "Label")
if (!all(required_cols %in% colnames(all_deg))) {
  stop("输入文件缺少列：",
       paste(setdiff(required_cols, colnames(all_deg)), collapse = ", "))
}

all_deg <- all_deg %>%
  dplyr::mutate(
    log2FoldChange = as.numeric(log2FoldChange),
    padj = as.numeric(padj),
    Direction = dplyr::case_when(
      !is.na(padj) & padj < padj_cutoff & log2FoldChange > lfc_cutoff ~ "up",
      !is.na(padj) & padj < padj_cutoff & log2FoldChange < -lfc_cutoff ~ "down",
      TRUE ~ NA_character_
    )
  )

preferred_celltypes <- c(
  "Cholinergic", "fru", "GABAergic", "Glia",
  "Kenyon", "Monoaminergic", "OPN"
)
observed_celltypes <- unique(as.character(all_deg$Cell_type))
cell_types <- preferred_celltypes[preferred_celltypes %in% observed_celltypes]
if (!setequal(cell_types, observed_celltypes)) {
  cell_types <- observed_celltypes
}

# 每个细胞类型参与 DESeq2 的全部基因
background_genes <- all_deg %>%
  dplyr::distinct(Cell_type, Gene) %>%
  dplyr::mutate(
    SYMBOL = map_symbols(Gene)
  ) %>%
  dplyr::filter(!is.na(SYMBOL), SYMBOL != "")

background_symbol_list <- split(background_genes$SYMBOL, background_genes$Cell_type)
background_symbol_list <- lapply(background_symbol_list, unique)
background_symbol_list <- background_symbol_list[cell_types]

background_entrez_list <- lapply(background_symbol_list, function(x) {
  bitr(
    x,
    fromType = "SYMBOL",
    toType = "ENTREZID",
    OrgDb = org.Dm.eg.db
  ) %>%
    dplyr::pull(ENTREZID) %>%
    unique()
})

background_summary <- data.frame(
  CellType = cell_types,
  BackgroundGeneN = sapply(cell_types, function(ct) {
    sum(all_deg$Cell_type == ct)
  }),
  BackgroundSymbolN = sapply(cell_types, function(ct) {
    length(background_symbol_list[[ct]])
  }),
  BackgroundEntrezN = sapply(cell_types, function(ct) {
    length(background_entrez_list[[ct]])
  }),
  stringsAsFactors = FALSE
)
write.csv(
  background_summary,
  file.path(root_dir, "01", "background_genes_by_celltype.csv"),
  row.names = FALSE
)
write.csv(
  background_genes,
  file.path(root_dir, "01", "background_genes_mapped.csv"),
  row.names = FALSE
)

message("细胞类型：", paste(cell_types, collapse = ", "))
print(background_summary)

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

message(
  "KEGG 通路数：",
  length(unique(kegg_terms$term2gene$term))
)

# =========================================================
# 5. GO ORA（BP）
# =========================================================

save_result <- function(obj, df, dir_out, tag) {
  dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)
  saveRDS(obj, file.path(dir_out, paste0(tag, ".rds")))
  if (!is.null(df)) {
    write.csv(df, file.path(dir_out, paste0(tag, ".csv")), row.names = FALSE)
  }
}

go_results <- list()
go_diagnostics <- list()

for (ont_use in ontologies) {
  message("\n========== GO ORA: ", ont_use, " ==========")
  ont_dir <- file.path(go_root, ont_use)
  dir.create(ont_dir, recursive = TRUE, showWarnings = FALSE)

  for (ct in cell_types) {
    universe_mapped <- background_symbol_list[[ct]]

    for (direction in directions) {
      genes_mapped <- all_deg %>%
        dplyr::filter(
          Cell_type == ct,
          Direction == direction
        ) %>%
        dplyr::pull(Gene) %>%
        map_symbols_unique() %>%
        intersect(universe_mapped)

      n_input <- length(genes_mapped)
      diag_row <- data.frame(
        CellType = ct,
        Direction = direction,
        Ontology = ont_use,
        BackgroundSymbolN = length(universe_mapped),
        InputGeneN = n_input,
        TestedTerms = 0,
        SignificantTerms = 0,
        stringsAsFactors = FALSE
      )

      if (n_input < min_genes) {
        message(ct, " | ", direction, " | 输入基因数 ", n_input, "，跳过")
        go_diagnostics[[length(go_diagnostics) + 1]] <- diag_row
        next
      }

      message(ct, " | ", direction, " | 输入基因数：", n_input)

      ego <- tryCatch(
        enrichGO(
          gene = genes_mapped,
          universe = universe_mapped,
          OrgDb = org.Dm.eg.db,
          keyType = key_type,
          ont = ont_use,
          pAdjustMethod = padj_method,
          pvalueCutoff = 1,
          qvalueCutoff = 1,
          readable = TRUE,
          minGSSize = min_genes,
          maxGSSize = max_set_size
        ),
        error = function(e) {
          message("  跳过（", conditionMessage(e), "）")
          NULL
        }
      )

      if (is.null(ego) || nrow(as.data.frame(ego)) == 0) {
        go_diagnostics[[length(go_diagnostics) + 1]] <- diag_row
        next
      }

      ego_full <- as.data.frame(ego) %>%
        dplyr::arrange(pvalue)
      ego_sig <- ego_full %>%
        dplyr::filter(pvalue < padj_cutoff)

      save_result(
        ego,
        ego_full,
        file.path(ont_dir, make.names(ct), direction),
        paste0("GO_", ont_use, "_", direction)
      )

      diag_row$TestedTerms <- nrow(ego_full)
      diag_row$SignificantTerms <- nrow(ego_sig)
      go_diagnostics[[length(go_diagnostics) + 1]] <- diag_row

      if (nrow(ego_sig) > 0) {
        ego_sig$CellType <- ct
        ego_sig$Direction <- direction
        ego_sig$Ontology <- ont_use
        ego_sig$InputGeneN <- n_input
        ego_sig$BackgroundSymbolN <- length(universe_mapped)
        go_results[[paste(ont_use, ct, direction, sep = "__")]] <- ego_sig
      }
    }
  }
}

if (length(go_results) > 0) {
  go_all <- dplyr::bind_rows(go_results)
  write.csv(
    go_all,
    file.path(go_root, "ALL_GO_ORA_summary.csv"),
    row.names = FALSE
  )
}

go_diag_all <- dplyr::bind_rows(go_diagnostics)
write.csv(
  go_diag_all,
  file.path(go_root, "ALL_GO_ORA_diagnostics.csv"),
  row.names = FALSE
)

message("\nGO ORA 完成：", go_root)

# =========================================================
# 6. KEGG ORA
# =========================================================

kegg_results <- list()
kegg_diagnostics <- list()

for (ct in cell_types) {
  universe_entrez <- background_entrez_list[[ct]]

  for (direction in directions) {
    message("\n========== KEGG ORA | ", ct, " | ", direction, " ==========")

    genes_mapped <- all_deg %>%
      dplyr::filter(
        Cell_type == ct,
        Direction == direction
      ) %>%
      dplyr::pull(Gene) %>%
      map_symbols_unique() %>%
      intersect(background_symbol_list[[ct]])

    gene_map <- bitr(
      genes_mapped,
      fromType = "SYMBOL",
      toType = "ENTREZID",
      OrgDb = org.Dm.eg.db
    )
    genes_entrez <- intersect(unique(gene_map$ENTREZID), universe_entrez)
    n_input <- length(genes_entrez)

    diag_row <- data.frame(
      CellType = ct,
      Direction = direction,
      BackgroundEntrezN = length(universe_entrez),
      InputGeneN = n_input,
      TestedPathways = 0,
      SignificantPathways = 0,
      stringsAsFactors = FALSE
    )

    if (n_input < min_genes) {
      message("输入基因数 ", n_input, "，跳过")
      kegg_diagnostics[[length(kegg_diagnostics) + 1]] <- diag_row
      next
    }

    message("输入基因数：", n_input)

    ekegg <- tryCatch(
      enricher(
        gene = genes_entrez,
        universe = universe_entrez,
        TERM2GENE = kegg_terms$term2gene,
        TERM2NAME = kegg_terms$term2name,
        pAdjustMethod = padj_method,
        pvalueCutoff = 1,
        qvalueCutoff = 1,
        minGSSize = min_genes,
        maxGSSize = max_set_size
      ),
      error = function(e) {
        message("  跳过（", conditionMessage(e), "）")
        NULL
      }
    )

    if (is.null(ekegg) || nrow(as.data.frame(ekegg)) == 0) {
      kegg_diagnostics[[length(kegg_diagnostics) + 1]] <- diag_row
      next
    }

    ekegg <- tryCatch(
      setReadable(ekegg, OrgDb = org.Dm.eg.db, keyType = "ENTREZID"),
      error = function(e) ekegg
    )

    ekegg_full <- as.data.frame(ekegg) %>%
      dplyr::arrange(pvalue)
    ekegg_sig <- ekegg_full %>%
      dplyr::filter(pvalue < padj_cutoff)

    save_result(
      ekegg,
      ekegg_full,
      file.path(kegg_root, make.names(ct), direction),
      paste0("KEGG_", direction)
    )

    diag_row$TestedPathways <- nrow(ekegg_full)
    diag_row$SignificantPathways <- nrow(ekegg_sig)
    kegg_diagnostics[[length(kegg_diagnostics) + 1]] <- diag_row

    if (nrow(ekegg_sig) > 0) {
      ekegg_sig$CellType <- ct
      ekegg_sig$Direction <- direction
      ekegg_sig$InputGeneN <- n_input
      ekegg_sig$BackgroundEntrezN <- length(universe_entrez)
      kegg_results[[paste(ct, direction, sep = "__")]] <- ekegg_sig
    }
  }
}

if (length(kegg_results) > 0) {
  kegg_all <- dplyr::bind_rows(kegg_results)
  write.csv(
    kegg_all,
    file.path(kegg_root, "ALL_KEGG_summary.csv"),
    row.names = FALSE
  )

  for (direction in directions) {
    sub <- kegg_all %>%
      dplyr::filter(Direction == direction)
    if (nrow(sub) == 0) next

    sub <- sub %>%
      dplyr::mutate(
        Term = ifelse(
          is.na(Description) | Description == "",
          paste0(ID, " | unnamed pathway"),
          paste0(ID, " | ", Description)
        ),
        neglog10p = -log10(pvalue)
      )

    p_mat <- sub %>%
      dplyr::select(Term, CellType, neglog10p) %>%
      tidyr::pivot_wider(
        names_from = CellType,
        values_from = neglog10p,
        values_fn = function(x) max(x, na.rm = TRUE)
      ) %>%
      tibble::column_to_rownames("Term")
    write.csv(
      p_mat,
      file.path(kegg_root, paste0("KEGG_neglog10p_matrix_", direction, ".csv")),
      row.names = TRUE
    )

    z_mat <- sub %>%
      dplyr::select(Term, CellType, zScore) %>%
      tidyr::pivot_wider(
        names_from = CellType,
        values_from = zScore,
        values_fn = function(x) mean(x, na.rm = TRUE)
      ) %>%
      tibble::column_to_rownames("Term")
    write.csv(
      z_mat,
      file.path(kegg_root, paste0("KEGG_zScore_matrix_", direction, ".csv")),
      row.names = TRUE
    )
  }
}

kegg_diag_all <- dplyr::bind_rows(kegg_diagnostics)
write.csv(
  kegg_diag_all,
  file.path(kegg_root, "ALL_KEGG_diagnostics.csv"),
  row.names = FALSE
)

message("\nORA 全部完成：", file.path(root_dir, "01"))
