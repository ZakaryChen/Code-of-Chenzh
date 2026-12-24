# =====================================================================
# tf_target_by_celltype.R
# ---------------------------------------------------------------------
# 目的：把 "转录因子 -> 靶基因"（tfs_target.tsv）与 "转录因子在各细胞类型
# 中的活性"（AUC / RSS 汇总表）、以及 "靶基因在各细胞类型中的表达" 拼到
# 一起，得到一张可以直接筛选的长表：
#
#   Celltype, TF, Regulon, Target,
#   TF_activity(平均 AUC), TF_RSS(细胞类型特异性), TF_rank(该类型内活性排名),
#   Target_mean_expr, Target_pct_expr, Target_expressed(是否 >= MIN_PCT)
#
# 用法：
#   Rscript tf_target_by_celltype.R
#
# 输出（写到 output_fly/tables/）：
#   TF_target_by_celltype.csv            全部 细胞类型 × TF × 靶基因
#   TF_target_by_celltype_expressed.csv  只保留 "靶基因在该类型中确实表达" 的行
#   TF_target_summary_by_celltype.csv    每个 细胞类型 × TF 的汇总（几个靶、几个表达）
# =====================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
  library(qs)
  library(Matrix)
})

# ------------------------- 路径与参数 -------------------------
test2_root <- Sys.getenv("TEST2_ROOT", "/data/home/shimw/SIBE/final_vision/06.Regulon/test2")
# 换成 output_mosquito 即可对蚊子跑同一套分析
out_dir <- Sys.getenv("SCENIC_OUT", file.path(test2_root, "output_fly"))
table_dir <- file.path(out_dir, "tables")

# 靶基因在该细胞类型中"算表达"的最低检出比例（%）
min_pct <- 10

# ------------------------- 读输入 -------------------------
message("[1/5] 读取对象与汇总表")
obj <- qread(file.path(out_dir, Sys.getenv("SCENIC_QS", "scenic_fly.qs")))
group_col <- Sys.getenv("SCENIC_GROUP", "fly_major_annotation")
if (!group_col %in% colnames(obj@meta.data)) stop("对象里没有分组列：", group_col)

# tfs_target.tsv 实际是逗号分隔、带引号表头（历史上由 fwrite 写成 .tsv 后缀）
targets <- fread(file.path(out_dir, "tfs_target.tsv"), sep = ",", header = TRUE)
setnames(targets, c("symbol", "tf", "target_gene"),
         c("regulon_raw", "TF", "Target"), skip_absent = TRUE)
targets$TF <- as.character(targets$TF)

# 活性表：行 = regulon（形如 "Atf3(+)"），列 = 细胞类型
activity <- fread(file.path(table_dir, "regulon_activity_by_celltype.csv"))
regulons <- activity[[1]]
celltypes <- setdiff(colnames(activity), colnames(activity)[1])
act_mat <- as.matrix(activity[, ..celltypes])
rownames(act_mat) <- regulons

# RSS 表：第一列是去掉括号后缀的 regulon 名
rss <- fread(file.path(table_dir, "regulon_RSS_by_celltype.csv"))
rss_names <- rss[[1]]
rss_mat <- as.matrix(rss[, ..celltypes])
rownames(rss_mat) <- rss_names

# ------------------------- 统一 regulon 命名 -------------------------
# 活性表：Atf3(+)      -> Atf3
# 靶基因表：Atf3 (7g)  -> Atf3
clean_regulon <- function(x) {
  x <- sub("\\(\\+\\)$", "", x)       # 去掉 (+)
  x <- sub("\\s*\\(\\d+g\\)$", "", x) # 去掉 (7g) 这类后缀
  trimws(x)
}
regulon_base <- clean_regulon(rownames(act_mat))
rownames(act_mat) <- regulon_base
rownames(rss_mat) <- clean_regulon(rownames(rss_mat))
targets$regulon_base <- clean_regulon(targets$regulon_raw)

# ------------------------- 计算靶基因在各细胞类型的表达 -------------------------
message("[2/5] 从 RNA assay 计算靶基因表达（均值 + 检出比例）")
rna <- LayerData(obj, assay = "RNA", layer = "data")
groups <- factor(obj@meta.data[[group_col]])
keep_cells <- !is.na(groups)
rna <- rna[, keep_cells, drop = FALSE]
groups <- droplevels(groups[keep_cells])

# 只算真正出现在网络里的靶基因，避免整张大矩阵上做无谓运算
all_targets <- unique(targets$Target)
idx <- match(toupper(all_targets), toupper(rownames(rna)))
idx <- idx[!is.na(idx)]
genes <- rownames(rna)[idx]

expr <- rna[genes, , drop = FALSE]
present <- as(expr > 0, "dMatrix")

# 每个细胞类型一个 0/1 指示向量，用稀疏矩阵乘法一次性算完所有组
indicator <- sparseMatrix(
  i = seq_len(ncol(expr)),
  j = as.integer(groups),
  x = 1,
  dims = c(ncol(expr), nlevels(groups)),
  dimnames = list(colnames(expr), levels(groups))
)
cell_n <- tabulate(as.integer(groups), nbins = nlevels(groups))
mean_expr <- as.matrix(expr %*% indicator) %*% diag(1 / cell_n)
pct_expr <- as.matrix(present %*% indicator) %*% diag(1 / cell_n) * 100
colnames(mean_expr) <- colnames(pct_expr) <- levels(groups)
rownames(mean_expr) <- rownames(pct_expr) <- genes

# ------------------------- 拼长表 -------------------------
message("[3/5] 拼装 细胞类型 x TF x 靶基因 长表")

# 每个细胞类型内，按平均 AUC 给转录因子排名
rank_mat <- apply(-act_mat, 2, rank, ties.method = "min")
rownames(rank_mat) <- rownames(act_mat)

rows <- vector("list", nlevels(groups))
for (ct in levels(groups)) {
  if (!ct %in% colnames(act_mat)) next

  # 该细胞类型下所有有活性的转录因子及其靶基因
  sub <- targets[regulon_base %in% rownames(act_mat)]
  if (nrow(sub) == 0) next

  tf_activity <- act_mat[sub$regulon_base, ct]
  tf_rss <- ifelse(sub$regulon_base %in% rownames(rss_mat),
                   rss_mat[sub$regulon_base, ct], NA_real_)
  tf_rank <- rank_mat[sub$regulon_base, ct]

  target_key <- match(toupper(sub$Target), toupper(genes))
  ok <- !is.na(target_key)

  # 矩阵取值的索引里不能出现 NA，先只对匹配上的行取值，其余留 NA
  t_mean <- rep(NA_real_, nrow(sub))
  t_pct <- rep(NA_real_, nrow(sub))
  if (any(ok)) {
    # 用列序号而不是列名取值：矩阵乘法后列名容易丢，用序号更稳
    ct_index <- match(ct, levels(groups))
    t_mean[ok] <- mean_expr[cbind(target_key[ok], ct_index)]
    t_pct[ok] <- pct_expr[cbind(target_key[ok], ct_index)]
  }

  rows[[ct]] <- data.table(
    Celltype = ct,
    TF = sub$TF,
    Regulon = sub$regulon_raw,
    Target = sub$Target,
    TF_activity = as.numeric(tf_activity),
    TF_RSS = as.numeric(tf_rss),
    TF_rank = as.numeric(tf_rank),
    Target_mean_expr = as.numeric(t_mean),
    Target_pct_expr = as.numeric(t_pct),
    Target_in_matrix = !is.na(target_key)
  )
}
long <- rbindlist(rows, use.names = TRUE)

# 只保留"靶基因在该细胞类型里确实检出"的行，作为更严格的一版
long_expressed <- long[!is.na(Target_pct_expr) & Target_pct_expr >= min_pct]

# 每个 细胞类型 x TF 的汇总
summary_tbl <- long[, .(
  n_targets = .N,
  n_targets_expressed = sum(!is.na(Target_pct_expr) & Target_pct_expr >= min_pct),
  TF_activity = TF_activity[1],
  TF_RSS = TF_RSS[1],
  TF_rank = TF_rank[1]
), by = .(Celltype, TF, Regulon)]

setorder(long, Celltype, TF_rank, TF, -Target_pct_expr)
setorder(long_expressed, Celltype, TF_rank, TF, -Target_pct_expr)
setorder(summary_tbl, Celltype, TF_rank)

# ------------------------- 写出 -------------------------
message("[4/5] 写出表格")
fwrite(long, file.path(table_dir, "TF_target_by_celltype.csv"))
fwrite(long_expressed, file.path(table_dir, "TF_target_by_celltype_expressed.csv"))
fwrite(summary_tbl, file.path(table_dir, "TF_target_summary_by_celltype.csv"))

# ------------------------- 控制台预览 -------------------------
message("[5/5] 完成，规模如下")
cat("长表行数：", nrow(long), "\n")
cat("表达过滤后行数：", nrow(long_expressed), "（阈值 Target_pct_expr >= ", min_pct, "%）\n")
cat("覆盖细胞类型：", length(unique(long$Celltype)), "，转录因子：", length(unique(long$TF)), "\n")
cat("写出目录：", table_dir, "\n\n")

cat("示例：Kenyon 中活性最强的 5 个转录因子及其表达靶基因数\n")
print(summary_tbl[Celltype == "Kenyon"][order(TF_rank)][1:5])
