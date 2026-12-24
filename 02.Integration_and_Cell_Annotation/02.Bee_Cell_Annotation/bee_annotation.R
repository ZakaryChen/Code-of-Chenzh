library(Seurat)
library(dplyr)
library(tidyr)
library(tibble)
library(ggplot2)

set.seed(123)
setwd("~/SIBE/final_vision/02.Integration_and_Cell_Annotation/02.Bee_Cell_Annotation")

seudt_bee <- readRDS("~/SIBE/final_vision/02.Integration_and_Cell_Annotation/01.Convert/seudt_bee.rds")
seudt_bee$bee_annotation_original <- seudt_bee$bee_annotation


# 提取需要重新注释的神经元


exclude_ct <- c(
  "Kenyon cells",
  "non-compact Kenyon cells",
  "inner-compact Kenyon cells",
  "astrocyte-like glia",
  "subperineurial glia",
  "cortex glia",
  "perineurial glia"
)

cells_keep <- WhichCells(
  seudt_bee,
  expression = !(bee_annotation %in% exclude_ct)
)

bee_sub <- subset(seudt_bee, cells = cells_keep)

bee_sub[["RNA"]] <- JoinLayers(bee_sub[["RNA"]])
bee_sub <- NormalizeData(bee_sub, verbose = FALSE)
bee_sub <- FindVariableFeatures(bee_sub, nfeatures = 3000, verbose = FALSE)
bee_sub <- ScaleData(bee_sub, verbose = FALSE)
bee_sub <- RunPCA(bee_sub, npcs = 50, verbose = FALSE)
bee_sub <- RunUMAP(bee_sub, dims = 1:50, verbose = FALSE)
bee_sub <- RunTSNE(bee_sub, dims = 1:50, verbose = FALSE)
bee_sub <- FindNeighbors(bee_sub, dims = 1:50, verbose = FALSE)
bee_sub <- FindClusters(bee_sub, resolution = 1, verbose = FALSE)


#Cluster markers


Idents(bee_sub) <- "seurat_clusters"

bee_markers <- FindAllMarkers(
  bee_sub,
  only.pos = TRUE,
  min.pct = 0.15,
  logfc.threshold = 0.25,
  test.use = "wilcox"
)

Markers_sigs <- bee_markers %>%
  filter(p_val_adj < 0.05) %>%
  group_by(cluster, gene) %>%
  slice_min(p_val_adj, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  select(cluster, gene, p_val_adj) %>%
  pivot_wider(
    names_from = gene,
    values_from = p_val_adj
  )


# Marker


all_genes <- rownames(bee_sub)

check_genes <- function(x) {
  x[x %in% all_genes]
}

MA_markers <- check_genes(c("VMAT", "TRHN", "TDC2"))
fru_markers <- check_genes(c("FRU", "BRU3", "TEI"))
OPN_markers <- check_genes(c("ACJ6", "OTP"))
Poxn_markers <- check_genes(c("POXN"))
# clock_markers
clock_markers <- check_genes(c("Per", "Cry2", "Cryl1", "CYC"))

np_genes <- check_genes(c(
  "SNPF", "CCHA2", "MIP", "DH31", "TK", "RYA", "FMRFA",
  "ASTA", "ASTC", "ITP", "CCAP", "ETH", "PBAN", "NPF",
  "AST", "SIFAMIDE", "MYOSUPPRESSIN", "CNMAMIDE", "DH44",
  "EH", "FLRFAMIDE", "KININ", "LOM", "MS", "NPLP1", "PDF",
  "PROCTOLIN", "PTTH", "RYAMIDE", "SIF", "TRISSIN"
))

NT_genes <- check_genes(
  c("CHAT", "VACHT", "VGLUT", "GAD1", "VGAT")
)

# 每个cluster命中多少marker
marker_hits <- function(df, genes) {
  genes <- intersect(genes, colnames(df))
  
  if (!length(genes)) {
    return(tibble(
      cluster = df$cluster,
      marker_n = 0
    ))
  }
  
  df %>%
    select(cluster, all_of(genes)) %>%
    mutate(marker_n = rowSums(!is.na(across(all_of(genes)))))
}


# 初始化


bee_sub$cluster_id <- as.character(bee_sub$seurat_clusters)
bee_sub$celltype_major <- "Unannotated"
bee_sub$annotation_source <- "Unannotated"
bee_sub$annotation_confidence <- "Unresolved"

anno_complete <- character()

remaining_clusters <- function(x) {
  setdiff(unique(x$cluster_id), anno_complete)
}

assign_cluster <- function(x, clusters, label, confidence, source) {
  if (!length(clusters)) return(x)
  
  idx <- x$cluster_id %in% clusters
  x$celltype_major[idx] <- label
  x$annotation_source[idx] <- source
  x$annotation_confidence[idx] <- confidence
  
  x
}


#  Monoaminergic


MA_clusters <- if ("VMAT" %in% colnames(Markers_sigs)) {
  Markers_sigs %>%
    filter(!is.na(VMAT)) %>%
    pull(cluster) %>%
    as.character()
} else {
  character()
}

MA_clusters <- intersect(MA_clusters, remaining_clusters(bee_sub))

bee_sub <- assign_cluster(
  bee_sub, MA_clusters,
  "Monoaminergic", "High", "Marker"
)

anno_complete <- c(anno_complete, MA_clusters)


# Fru / OPN / Poxn / Clock


fru_clusters <- marker_hits(Markers_sigs, fru_markers) %>%
  filter(marker_n >= min(2, length(fru_markers))) %>%
  pull(cluster) %>%
  as.character()

OPN_clusters <- marker_hits(Markers_sigs, OPN_markers) %>%
  filter(marker_n >= 1) %>%
  pull(cluster) %>%
  as.character()

Poxn_clusters <- marker_hits(Markers_sigs, Poxn_markers) %>%
  filter(marker_n >= 1) %>%
  pull(cluster) %>%
  as.character()

Clock_clusters <- marker_hits(Markers_sigs, clock_markers) %>%
  filter(marker_n >= min(2, length(clock_markers))) %>%
  pull(cluster) %>%
  as.character()

special <- list(
  fru = fru_clusters,
  OPN = OPN_clusters,
  Poxn = Poxn_clusters,
  Clock = Clock_clusters
)

for (ct in names(special)) {
  
  cl <- intersect(
    special[[ct]],
    remaining_clusters(bee_sub)
  )
  
  bee_sub <- assign_cluster(
    bee_sub, cl,
    ct, "Medium", "Marker"
  )
  
  anno_complete <- c(anno_complete, cl)
}


# Neuropeptidergic

np_specificity <- Markers_sigs %>%
  select(cluster, any_of(np_genes)) %>%
  pivot_longer(
    -cluster,
    names_to = "gene",
    values_to = "p_val_adj"
  ) %>%
  filter(!is.na(p_val_adj)) %>%
  group_by(gene) %>%
  summarise(
    n_cluster = n_distinct(cluster),
    .groups = "drop"
  )

n_cluster <- n_distinct(Markers_sigs$cluster)

np_specific <- np_specificity %>%
  filter(
    n_cluster <= max(1, ceiling(n_cluster * 0.05))
  ) %>%
  pull(gene)

print(np_specific)

if (length(np_specific) > 0) {
  
  np_cluster <- Markers_sigs %>%
    select(cluster, any_of(np_specific)) %>%
    pivot_longer(
      -cluster,
      names_to = "gene",
      values_to = "p_val_adj"
    ) %>%
    filter(!is.na(p_val_adj)) %>%
    group_by(cluster) %>%
    summarise(
      n_np = n_distinct(gene),
      np_genes = paste(sort(unique(gene)), collapse = "_"),
      .groups = "drop"
    )
  
  NP_high <- np_cluster %>%
    filter(n_np >= 2) %>%
    pull(cluster) %>%
    as.character()
  
  NP_medium <- np_cluster %>%
    filter(n_np == 1) %>%
    pull(cluster) %>%
    as.character()
  
} else {
  
  np_cluster <- tibble(
    cluster = character(),
    n_np = integer(),
    np_genes = character()
  )
  
  NP_high <- character()
  NP_medium <- character()
  
}

NP_high <- intersect(NP_high, remaining_clusters(bee_sub))

bee_sub <- assign_cluster(
  bee_sub, NP_high,
  "Neuropeptidergic",
  "High",
  "Neuropeptide-marker"
)

anno_complete <- c(anno_complete, NP_high)

NP_medium <- intersect(NP_medium, remaining_clusters(bee_sub))

bee_sub <- assign_cluster(
  bee_sub, NP_medium,
  "Neuropeptidergic",
  "Medium",
  "Neuropeptide-marker"
)

anno_complete <- c(anno_complete, NP_medium)


#  Neurotransmitter


remaining <- remaining_clusters(bee_sub)

NT_clusters <- Markers_sigs %>%
  filter(cluster %in% remaining) %>%
  select(cluster, any_of(NT_genes)) %>%
  mutate(
    celltype = case_when(
      !is.na(CHAT) | !is.na(VACHT) ~ "Cholinergic",
      !is.na(VGLUT) ~ "Glutamatergic",
      !is.na(GAD1) | !is.na(VGAT) ~ "GABAergic",
      TRUE ~ "Unannotated"
    )
  )

for (ct in c("Cholinergic", "Glutamatergic", "GABAergic")) {
  
  cl <- NT_clusters %>%
    filter(celltype == ct) %>%
    pull(cluster) %>%
    as.character()
  
  cl <- intersect(cl, remaining_clusters(bee_sub))
  
  bee_sub <- assign_cluster(
    bee_sub, cl,
    ct, "Medium", "Neurotransmitter-marker"
  )
  
  anno_complete <- c(anno_complete, cl)
}

# Cluster annotation
cluster_annotation <- bee_sub@meta.data %>%
  group_by(
    cluster_id,
    celltype_major,
    annotation_source,
    annotation_confidence
  ) %>%
  summarise(
    n = n(),
    bee_annotation = paste(
      sort(unique(bee_annotation_original)),
      collapse = "; "
    ),
    .groups = "drop"
  )

write.csv(
  cluster_annotation,
  "bee_cluster_annotation_hierarchical.csv",
  row.names = FALSE
)


#映射回完整 Seurat object
seudt_bee$bee_major_annotation <- "Unannotated"
seudt_bee$annotation_source <- "Marker"
seudt_bee$annotation_confidence <- "Unresolved"

# 已有明确作者注释
seudt_bee$bee_major_annotation[
  seudt_bee$bee_annotation_original %in%
    c("Kenyon cells",
      "non-compact Kenyon cells",
      "inner-compact Kenyon cells")
] <- "Kenyon"

seudt_bee$bee_major_annotation[
  seudt_bee$bee_annotation_original %in%
    c(
      "astrocyte-like glia",
      "subperineurial glia",
      "cortex glia",
      "perineurial glia"
    )
] <- "Glia"

# 将重新注释结果映射回原对象
common_cells <- intersect(
  colnames(seudt_bee),
  colnames(bee_sub)
)

idx_full <- match(common_cells, colnames(seudt_bee))
idx_sub <- match(common_cells, colnames(bee_sub))

seudt_bee$bee_major_annotation[idx_full] <- bee_sub$celltype_major[idx_sub]

seudt_bee$annotation_source[idx_full] <-bee_sub$annotation_source[idx_sub]

seudt_bee$annotation_confidence[idx_full] <- bee_sub$annotation_confidence[idx_sub]


# 统计


celltype_frequency <- seudt_bee@meta.data %>%
  count(bee_major_annotation, name = "n") %>%
  mutate(percent = n / sum(n) * 100) %>%
  arrange(desc(percent))

print(celltype_frequency)

write.csv(celltype_frequency,"bee_major_celltype_frequency.csv",row.names = FALSE)

# 原始 annotation 与最终 annotation
annotation_crosscheck <- table(
  seudt_bee$bee_annotation_original,
  seudt_bee$bee_major_annotation,
  useNA = "ifany"
)

write.csv(as.data.frame(annotation_crosscheck), "bee_annotation_crosscheck.csv",row.names = FALSE)


# 12. 可视化
DimPlot(bee_sub,reduction = "umap",
  group.by = "celltype_major",
  label = TRUE,
  repel = TRUE
) +
  ggtitle("Apis mellifera brain")

marker_check <- unique(c(
  MA_markers,
  fru_markers,
  OPN_markers,
  Poxn_markers,
  clock_markers,
  np_genes,
  NT_genes
))

marker_check <- intersect(
  marker_check,
  rownames(bee_sub)
)

if (length(marker_check) > 0) {
  
  FeaturePlot(
    bee_sub,
    features = marker_check,
    reduction = "umap",
    ncol = 4,
    order = TRUE
  )
  
  DotPlot(
    bee_sub,
    features = marker_check,
    group.by = "celltype_major"
  ) +
    RotatedAxis()
}


#  保存
saveRDS(seudt_bee,"seudt_bee_major_annotated.rds")
saveRDS(bee_sub,"seudt_bee_sub_hierarchical.rds")
saveRDS(bee_markers,"bee_cluster_markers.rds")
saveRDS(Markers_sigs,"bee_Markers_sigs.rds")
saveRDS(np_cluster,"bee_neuropeptide_cluster_markers.rds")

