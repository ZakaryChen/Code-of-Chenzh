## ==================================================================
## 00_config.R — Shared configuration
## ==================================================================
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(readr)
  library(ggplot2)
})

set.seed(20261029)
options(stringsAsFactors = FALSE)
options(future.globals.maxSize = 50 * 1024^3)

PROJECT <- "/data/home/shimw/SIBE/final_vision"         
CLEAN <- PROJECT                                         
ANNOT_DIR <- file.path(CLEAN, "02.Integration_and_Cell_Annotation",
                       "02.Bee_Cell_Annotation_NEW")
OUT_DIR <- file.path(CLEAN, "02.Integration_and_Cell_Annotation",
                     "05.Label_Homology_MetaNeighbor")

BEE_RDS <- file.path(ANNOT_DIR, "results", "rds",
                     "seudt_bee_nonoptic_main_v2.rds")
FLY_RDS <- file.path(ANNOT_DIR, "results", "rds",
                     "seudt_fly_annotated_v2.rds")

TABLE_DIR <- file.path(OUT_DIR, "results", "tables")
## Shared 1:1 orthologue gene set. It used to be written by the cross-species
## integration stage (03.Integration/NEW/integration_v2.R); that stage is not
## part of the final submission, so the set is produced here instead and cached
## in this stage's results/tables for downstream users
## (e.g. 06.Regulon/test2/other_figures/14_tf_target_functional_enrichment.R).
SHARED_GENES_FILE <- file.path(TABLE_DIR, "shared_genes.txt")
FIG_DIR <- file.path(OUT_DIR, "results", "figures")
RDS_DIR <- file.path(OUT_DIR, "results", "rds")
for (d in c(TABLE_DIR, FIG_DIR, RDS_DIR)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

GROUP_LEVELS <- c(
  "Glia", "Kenyon", "Monoaminergic", "OPN", "fru",
  "Cholinergic", "GABAergic"
)

GROUP_COLORS <- c(
  "Glia" = "#8C9E7A",
  "Kenyon" = "#4C72B0",
  "Monoaminergic" = "#E07A5F",
  "OPN" = "#C77DA8",
  "fru" = "#B5525C",
  "Cholinergic" = "#2E5E6E",
  "GABAergic" = "#7FB069"
)

SPECIES_LEVELS <- c("Honeybee", "Drosophila")
SPECIES_COLORS <- c(Honeybee = "#F58518", Drosophila = "#4C78A8")

## Canonical marker panel used to build the MetaNeighbor variable-gene set.
CANONICAL_MARKERS <- list(
  Glia = c("TSP5D", "CAH1", "AXO", "EAAT1", "IRK2"),
  Kenyon = c("PKA-C1", "DAC", "HR51", "CG30158"),
  Monoaminergic = c("VMAT", "TDC2", "CG2269", "HTH"),
  OPN = c("ACJ6", "OTP", "NMO"),
  fru = c("FRU", "TEI", "TEH1"),
  Cholinergic = c("CHAT", "VACHT"),
  GABAergic = c("GAD1", "VGAT")
)

TOP_N_MARKERS <- 100L
N_PSEUDO_CELLS <- 30L
CELLS_PER_PSEUDO_CELL <- 10L
N_METANEIGHBOR_REPS <- 20L

BEE_LABELS <- paste("Honeybee", GROUP_LEVELS, sep = "|")
FLY_LABELS <- paste("Drosophila", GROUP_LEVELS, sep = "|")
METANEIGHBOR_LABELS <- c(BEE_LABELS, FLY_LABELS)

msg <- function(...) {
  cat(format(Sys.time(), "[%H:%M:%S] "), ..., "\n", sep = "")
  flush(stdout())
}

read_species_object <- function(path, species_name) {
  if (!file.exists(path)) stop("Missing input: ", path)
  obj <- readRDS(path)
  DefaultAssay(obj) <- "RNA"
  if (length(Layers(obj[["RNA"]])) > 1L) {
    obj[["RNA"]] <- JoinLayers(obj[["RNA"]])
  }
  if (!"comparison_group" %in% colnames(obj@meta.data)) {
    stop("comparison_group is missing from ", path)
  }
  obj$comparison_group <- as.character(obj$comparison_group)
  keep <- obj$comparison_group %in% GROUP_LEVELS
  if (any(!keep)) obj <- subset(obj, cells = colnames(obj)[keep])
  obj$comparison_group <- factor(
    obj$comparison_group,
    levels = intersect(GROUP_LEVELS, unique(obj$comparison_group))
  )
  obj$Species <- species_name
  Idents(obj) <- "comparison_group"
  obj
}

## Shared gene symbols between the two annotated objects. This reproduces the
## definition previously used by the integration stage: a case-sensitive
## intersection of the two sets of gene symbols (curated 1:1 orthologues carry
## the same symbol). The result is written to SHARED_GENES_FILE so that later
## stages read the same set from this directory.
load_shared_genes <- function(bee, fly) {
  shared <- sort(intersect(rownames(bee), rownames(fly)))
  if (length(shared) < 500) stop("Too few shared genes: ", length(shared))
  dir.create(dirname(SHARED_GENES_FILE), recursive = TRUE, showWarnings = FALSE)
  writeLines(shared, SHARED_GENES_FILE)
  msg("Shared genes written: ", length(shared), " -> ", SHARED_GENES_FILE)
  sort(unique(toupper(shared)))
}

get_counts <- function(obj) {
  GetAssayData(obj, assay = "RNA", layer = "counts")
}

write_csv <- function(x, name) {
  write.csv(x, file.path(TABLE_DIR, name), row.names = FALSE)
}

theme_pub <- function(base_size = 11) {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold", hjust = 0),
      legend.title = element_text(face = "bold"),
      axis.text.x = element_text(angle = 45, hjust = 1)
    )
}

save_plot <- function(plot, stem, width, height, dpi = 300) {
  ggsave(file.path(FIG_DIR, paste0(stem, ".pdf")), plot,
         width = width, height = height, limitsize = FALSE)
  ggsave(file.path(FIG_DIR, paste0(stem, ".png")), plot,
         width = width, height = height, dpi = dpi, limitsize = FALSE)
}

## ==================================================================
## 01_marker_reciprocity.R — Within-species marker discovery only
## ==================================================================
## Purpose in final version: produce per-species top-marker tables that
## 02 uses to build the MetaNeighbor variable-gene set. Marker-overlap
## and marker-transfer analyses have been removed.

msg("Reading species-specific objects")
bee <- read_species_object(BEE_RDS, "Honeybee")
fly <- read_species_object(FLY_RDS, "Drosophila")
shared_genes <- load_shared_genes(bee, fly)
msg("Cells retained: bee=", ncol(bee), ", fly=", ncol(fly))
msg("Shared genes: ", length(shared_genes))

group_counts <- bind_rows(
  as.data.frame(table(Species = bee$Species, comparison_group = bee$comparison_group)),
  as.data.frame(table(Species = fly$Species, comparison_group = fly$comparison_group))
)
colnames(group_counts) <- c("Species", "comparison_group", "n_cells")
write_csv(group_counts, "label_cell_counts.csv")

## ------------------------------------------------------------------
## Data-driven markers within each species
## ------------------------------------------------------------------
find_markers <- function(obj, species_name) {
  msg("FindAllMarkers: ", species_name)
  Idents(obj) <- "comparison_group"
  m <- FindAllMarkers(
    obj,
    assay = "RNA",
    only.pos = TRUE,
    min.pct = 0.10,
    logfc.threshold = 0.25,
    test.use = "wilcox",
    verbose = FALSE
  )
  if (!nrow(m)) stop("No markers returned for ", species_name)
  m$gene <- toupper(m$gene)
  m <- m[m$gene %in% shared_genes, , drop = FALSE]
  m$pct_diff <- pmax(0, m$pct.1 - m$pct.2)
  m$rank_score <- m$avg_log2FC * (0.5 + m$pct_diff)
  m <- m %>%
    group_by(cluster) %>%
    arrange(desc(rank_score), p_val_adj, .by_group = TRUE) %>%
    mutate(marker_rank = row_number()) %>%
    ungroup() %>%
    arrange(cluster, marker_rank)
  m$Species <- species_name
  m
}

bee_markers <- find_markers(bee, "Honeybee")
fly_markers <- find_markers(fly, "Drosophila")
write_csv(bee_markers %>% filter(marker_rank <= 300), "top_markers_bee_top300.csv")
write_csv(fly_markers %>% filter(marker_rank <= 300), "top_markers_fly_top300.csv")

msg("Marker discovery finished")

## ==================================================================
## 02_pseudocell_metaneighbor.R — Official MetaNeighborUS analysis
## ==================================================================
suppressPackageStartupMessages({
  library(SummarizedExperiment)
  library(MetaNeighbor)
})

msg("Reading independently annotated species objects")
bee <- read_species_object(BEE_RDS, "Honeybee")
fly <- read_species_object(FLY_RDS, "Drosophila")
shared_genes <- load_shared_genes(bee, fly)
msg("Cells retained: bee=", ncol(bee), ", fly=", ncol(fly))
msg("Shared one-to-one orthologs: ", length(shared_genes))

## ------------------------------------------------------------------
## 1. Genes passed to MetaNeighborUS()
## ------------------------------------------------------------------
bee_markers <- read.csv(
  file.path(TABLE_DIR, "top_markers_bee_top300.csv"),
  stringsAsFactors = FALSE,
  check.names = FALSE
)
fly_markers <- read.csv(
  file.path(TABLE_DIR, "top_markers_fly_top300.csv"),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

bee_top <- bee_markers %>% filter(marker_rank <= TOP_N_MARKERS)
fly_top <- fly_markers %>% filter(marker_rank <= TOP_N_MARKERS)
marker_genes <- unique(c(
  toupper(bee_top$gene),
  toupper(fly_top$gene),
  toupper(unlist(CANONICAL_MARKERS, use.names = FALSE))
))
marker_genes <- intersect(marker_genes, shared_genes)
if (length(marker_genes) < 100L) {
  stop("Too few marker genes for MetaNeighborUS: ", length(marker_genes))
}
writeLines(marker_genes, file.path(TABLE_DIR, "metaneighbor_gene_set.txt"))
msg("Marker/canonical genes passed to MetaNeighborUS: ", length(marker_genes))

## ------------------------------------------------------------------
## 2. Pseudo-cell construction and sample-wise normalisation
## ------------------------------------------------------------------
select_shared_counts <- function(obj, genes) {
  counts <- get_counts(obj)
  gene_index <- match(genes, toupper(rownames(counts)))
  if (anyNA(gene_index)) {
    stop("Missing shared genes in ", unique(obj$Species), ": ",
         sum(is.na(gene_index)))
  }
  out <- counts[gene_index, , drop = FALSE]
  rownames(out) <- genes
  out
}

bee_counts <- select_shared_counts(bee, shared_genes)
fly_counts <- select_shared_counts(fly, shared_genes)

make_pseudocells <- function(counts, meta, species_name, seed) {
  set.seed(seed)
  matrices <- list()
  metadata <- list()
  
  for (group in GROUP_LEVELS) {
    cells <- colnames(counts)[meta$comparison_group == group]
    n_pc <- min(N_PSEUDO_CELLS, floor(length(cells) / CELLS_PER_PSEUDO_CELL))
    if (n_pc < 5L) {
      stop("Too few cells for pseudo-cells in ", species_name, " ", group)
    }
    
    use_n <- n_pc * CELLS_PER_PSEUDO_CELL
    selected <- sample(cells, size = use_n, replace = FALSE)
    pc <- matrix(
      0,
      nrow = length(marker_genes),
      ncol = n_pc,
      dimnames = list(marker_genes,
                      paste(species_name, group, seq_len(n_pc), sep = "|"))
    )
    
    for (i in seq_len(n_pc)) {
      idx <- selected[((i - 1L) * CELLS_PER_PSEUDO_CELL + 1L):
                        (i * CELLS_PER_PSEUDO_CELL)]
      pc[, i] <- Matrix::rowSums(counts[marker_genes, idx, drop = FALSE])
    }
    
    matrices[[group]] <- pc
    metadata[[group]] <- data.frame(
      pseudo_cell = colnames(pc),
      study_id = species_name,
      cell_type = group,
      n_cells_used = CELLS_PER_PSEUDO_CELL,
      stringsAsFactors = FALSE
    )
  }
  
  list(
    counts = do.call(cbind, matrices),
    metadata = bind_rows(metadata)
  )
}

normalise_pseudocells <- function(counts) {
  lib_size <- colSums(counts)
  if (any(lib_size <= 0)) stop("A pseudo-cell has zero library size")
  log1p(sweep(counts, 2, lib_size, "/") * 1e4)
}

## ------------------------------------------------------------------
## 3. Run MetaNeighborUS() on repeated pseudo-cell partitions
## ------------------------------------------------------------------
run_metaneighbor_once <- function(rep_id) {
  seed <- 20261029L + rep_id
  bee_pc <- make_pseudocells(bee_counts, bee@meta.data, "Honeybee", seed)
  fly_pc <- make_pseudocells(fly_counts, fly@meta.data, "Drosophila", seed + 10000L)
  
  pc_counts <- cbind(bee_pc$counts, fly_pc$counts)
  pc_meta <- bind_rows(bee_pc$metadata, fly_pc$metadata)
  stopifnot(identical(colnames(pc_counts), pc_meta$pseudo_cell))
  
  pc_norm <- normalise_pseudocells(pc_counts)
  dat <- SummarizedExperiment(
    assays = list(logcounts = pc_norm),
    colData = S4Vectors::DataFrame(
      study_id = pc_meta$study_id,
      cell_type = pc_meta$cell_type
    )
  )
  
  auroc <- MetaNeighbor::MetaNeighborUS(
    var_genes = marker_genes,
    dat = dat,
    i = 1,
    study_id = pc_meta$study_id,
    cell_type = pc_meta$cell_type,
    trained_model = NULL,
    fast_version = TRUE,
    node_degree_normalization = TRUE,
    one_vs_best = FALSE,
    symmetric_output = TRUE
  )
  
  missing_labels <- setdiff(METANEIGHBOR_LABELS, rownames(auroc))
  if (length(missing_labels)) {
    stop("MetaNeighborUS omitted labels: ", paste(missing_labels, collapse = ", "))
  }
  
  list(
    auroc = auroc[METANEIGHBOR_LABELS, METANEIGHBOR_LABELS, drop = FALSE],
    metadata = pc_meta
  )
}

msg("Running MetaNeighborUS for ", N_METANEIGHBOR_REPS,
    " pseudo-cell replicates")
replicate_array <- array(
  NA_real_,
  dim = c(length(METANEIGHBOR_LABELS), length(METANEIGHBOR_LABELS),
          N_METANEIGHBOR_REPS),
  dimnames = list(METANEIGHBOR_LABELS, METANEIGHBOR_LABELS,
                  paste0("rep", seq_len(N_METANEIGHBOR_REPS)))
)

first_pc_metadata <- NULL
for (rep_id in seq_len(N_METANEIGHBOR_REPS)) {
  msg("MetaNeighborUS replicate ", rep_id, "/", N_METANEIGHBOR_REPS)
  fit <- run_metaneighbor_once(rep_id)
  replicate_array[, , rep_id] <- fit$auroc
  if (rep_id == 1L) first_pc_metadata <- fit$metadata
}

mean_auroc <- apply(replicate_array, c(1, 2), mean, na.rm = TRUE)
sd_auroc <- apply(replicate_array, c(1, 2), sd, na.rm = TRUE)

write.csv(mean_auroc, file.path(TABLE_DIR, "metaneighbor_us_14x14_mean.csv"))
write.csv(sd_auroc, file.path(TABLE_DIR, "metaneighbor_us_14x14_sd.csv"))
write_csv(first_pc_metadata, "metaneighbor_pseudocell_metadata_rep01.csv")

rep_long <- as.data.frame(as.table(replicate_array), stringsAsFactors = FALSE)
colnames(rep_long) <- c("test_label", "train_label", "replicate", "auroc")
write_csv(rep_long, "metaneighbor_us_replicates_long.csv")

## ------------------------------------------------------------------
## 4. Cross-species matrix and matched-versus-best-other summaries
## ------------------------------------------------------------------
bee_labels <- BEE_LABELS
fly_labels <- FLY_LABELS
cross_mean <- mean_auroc[bee_labels, fly_labels, drop = FALSE]
cross_sd <- sd_auroc[bee_labels, fly_labels, drop = FALSE]
rownames(cross_mean) <- colnames(cross_mean) <- GROUP_LEVELS
rownames(cross_sd) <- colnames(cross_sd) <- GROUP_LEVELS
write.csv(cross_mean, file.path(TABLE_DIR, "metaneighbor_us_7x7_bee_fly_mean.csv"))
write.csv(cross_sd, file.path(TABLE_DIR, "metaneighbor_us_7x7_bee_fly_sd.csv"))

summarise_orientation <- function(mat, direction) {
  bind_rows(lapply(GROUP_LEVELS, function(group) {
    others <- setdiff(colnames(mat), group)
    values <- mat[group, ]
    best_other <- others[which.max(values[others])]
    data.frame(
      comparison_group = group,
      direction = direction,
      matched_auroc = unname(values[group]),
      best_other_auroc = unname(values[best_other]),
      best_other_group = best_other,
      margin = unname(values[group] - values[best_other]),
      matched_rank = unname(rank(-values, ties.method = "min")[group]),
      stringsAsFactors = FALSE
    )
  }))
}

bee_rows <- summarise_orientation(cross_mean, "bee_rows_vs_fly_columns")
fly_rows <- summarise_orientation(t(cross_mean), "fly_rows_vs_bee_columns")
summary_long <- bind_rows(bee_rows, fly_rows)
write_csv(summary_long, "metaneighbor_us_summary_long.csv")

matched_sd_map <- setNames(diag(cross_sd), GROUP_LEVELS)
summary_wide <- summary_long %>%
  pivot_wider(
    id_cols = comparison_group,
    names_from = direction,
    values_from = c(matched_auroc, best_other_auroc, best_other_group,
                    margin, matched_rank),
    names_glue = "{direction}_{.value}"
  ) %>%
  mutate(
    matched_auroc_mean = rowMeans(
      cbind(bee_rows_vs_fly_columns_matched_auroc,
            fly_rows_vs_bee_columns_matched_auroc)
    ),
    matched_auroc_sd = unname(matched_sd_map[comparison_group])
  ) %>%
  arrange(desc(matched_auroc_mean))
write_csv(summary_wide, "metaneighbor_us_summary.csv")

## ------------------------------------------------------------------
## 5. Parameters and reproducibility record
## ------------------------------------------------------------------
parameters <- data.frame(
  software = "MetaNeighbor",
  version = as.character(packageVersion("MetaNeighbor")),
  function_used = "MetaNeighborUS",
  variable_genes = "union of within-species top-100 markers and canonical panel",
  n_variable_genes = length(marker_genes),
  shared_one_to_one_genes = length(shared_genes),
  pseudo_cells_per_label = N_PSEUDO_CELLS,
  cells_per_pseudo_cell = CELLS_PER_PSEUDO_CELL,
  n_replicates = N_METANEIGHBOR_REPS,
  normalisation = "CP10K + log1p; MetaNeighborUS internal rank normalisation",
  fast_version = TRUE,
  node_degree_normalization = TRUE,
  one_vs_best = FALSE,
  symmetric_output = TRUE,
  seed_first_replicate = 20261030L,
  stringsAsFactors = FALSE
)
write_csv(parameters, "metaneighbor_us_parameters.csv")

saveRDS(
  list(
    replicate_auroc = replicate_array,
    mean_auroc = mean_auroc,
    sd_auroc = sd_auroc,
    parameters = parameters
  ),
  file.path(RDS_DIR, "metaneighbor_us_replicates.rds")
)

msg("MetaNeighborUS analysis finished")

## ==================================================================
## 03_visualize.R — Figure 2A and 2C only
## ==================================================================
suppressPackageStartupMessages({
  library(patchwork)
  library(scales)
})

read_matrix <- function(file) {
  as.matrix(read.csv(file, row.names = 1, check.names = FALSE))
}

matrix_df <- function(mat, row_label = "row_label", col_label = "col_label") {
  df <- as.data.frame(as.table(mat), stringsAsFactors = FALSE)
  colnames(df) <- c(row_label, col_label, "value")
  df
}

# 1. 在函数参数里加一个 text_size = 2.9
plot_matrix <- function(mat, title, subtitle = NULL, text_digits = 2,
                        limits = c(0, 1), show_text = TRUE,
                        row_levels = NULL, col_levels = NULL,
                        palette = c("#f7fbff", "#c6dbef", "#fdae6b", "#b2182b"),
                        fill_label = "AUROC",
                        text_size = 2.9) {
  df <- matrix_df(mat)
  if (!is.null(row_levels)) df$row_label <- factor(df$row_label, levels = row_levels)
  if (!is.null(col_levels)) df$col_label <- factor(df$col_label, levels = col_levels)
  
  p <- ggplot(df, aes(x = col_label, y = row_label, fill = value)) +
    geom_tile(color = "white", linewidth = 0.4) +
    labs(title = title, subtitle = subtitle, x = NULL, y = NULL,
         fill = fill_label) +
    theme_pub() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  if (show_text) {
    p <- p + geom_text(
      aes(label = ifelse(is.na(value), "", sprintf(
        paste0("%.", text_digits, "f"), value
      ))),
      size = text_size  # 2. 把写死的 2.9 改为变量 text_size
    )
  }
  
  p + scale_fill_gradientn(
    colours = palette,
    limits = limits,
    oob = scales::squish,
    na.value = "grey90"
  )
}

## ------------------------------------------------------------------
## Inputs
## ------------------------------------------------------------------
cross_mean <- read_matrix(file.path(TABLE_DIR, "metaneighbor_us_7x7_bee_fly_mean.csv"))
summary_wide <- read.csv(file.path(TABLE_DIR, "metaneighbor_us_summary.csv"),
                         stringsAsFactors = FALSE, check.names = FALSE)

## ------------------------------------------------------------------
## Figure 2A: MetaNeighborUS cross-species AUROC
## ------------------------------------------------------------------
p_cross <- plot_matrix(
  cross_mean,
  "MetaNeighborUS cross-species AUROC",
  "Rows: bee labels; columns: fly labels; boxed cells are matched labels",
  limits = c(0, 1),
  row_levels = GROUP_LEVELS,
  col_levels = GROUP_LEVELS,
  palette = c("#fff7bc", "#fec44f", "#d95f0e", "#993404"),
  text_size = 4.5  
)
matched_cells <- data.frame(
  row_label = factor(GROUP_LEVELS, levels = GROUP_LEVELS),
  col_label = factor(GROUP_LEVELS, levels = GROUP_LEVELS)
)
p_cross <- p_cross + geom_tile(
  data = matched_cells,
  aes(x = col_label, y = row_label),
  inherit.aes = FALSE,
  fill = NA,
  colour = "black",
  linewidth = 0.9
)
save_plot(p_cross, "Figure2A_metaneighbor_us_cross_species_auroc", width = 8, height = 6.5)


## ------------------------------------------------------------------
## Figure 2C: Matched-label AUROC across replicates
## ------------------------------------------------------------------
p_matched <- summary_wide %>%
  mutate(comparison_group = factor(comparison_group, levels = rev(GROUP_LEVELS))) %>%
  ggplot(aes(x = matched_auroc_mean, y = comparison_group)) +
  geom_vline(xintercept = c(0.80, 0.90), linetype = c("dashed", "dotted"),
             colour = "grey55") +
  geom_errorbar(aes(xmin = pmax(0, matched_auroc_mean - matched_auroc_sd),
                    xmax = pmin(1, matched_auroc_mean + matched_auroc_sd)),
                width = 0.15, orientation = "y", colour = "grey45") +
  geom_point(size = 3, colour = "#b2182b") +
  scale_x_continuous(limits = c(0.55, 1.02), breaks = seq(0.6, 1.0, 0.1)) +
  labs(title = "Matched-label AUROC across replicates",
       subtitle = "Mean and SD across pseudo-cell partitions",
       x = "AUROC", y = NULL) +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5))
save_plot(p_matched, "Figure2C_matched_auroc_across_replicates",
          width = 6.5, height = 5)

## ------------------------------------------------------------------
## Text summary: statistical evidence only
## ------------------------------------------------------------------
table_data <- summary_wide %>%
  arrange(desc(matched_auroc_mean))

result_table <- c(
  "| Label | Matched AUROC | SD | Bee-row rank | Fly-row rank | Best other (bee-row / fly-row) |",
  "|---|---:|---:|---:|---:|---|",
  vapply(seq_len(nrow(table_data)), function(i) {
    paste0("| ", table_data$comparison_group[i],
           " | ", sprintf("%.3f", table_data$matched_auroc_mean[i]),
           " | ", sprintf("%.3f", table_data$matched_auroc_sd[i]),
           " | ", table_data$bee_rows_vs_fly_columns_matched_rank[i],
           " | ", table_data$fly_rows_vs_bee_columns_matched_rank[i],
           " | ", table_data$bee_rows_vs_fly_columns_best_other_group[i],
           " / ", table_data$fly_rows_vs_bee_columns_best_other_group[i],
           " |")
  }, character(1))
)

discordant_lines <- table_data %>%
  filter(bee_rows_vs_fly_columns_matched_rank > 1 |
           fly_rows_vs_bee_columns_matched_rank > 1) %>%
  mutate(line = paste0(
    "- ", comparison_group,
    ": matched AUROC=", sprintf("%.3f", matched_auroc_mean),
    "; bee-row best other=", bee_rows_vs_fly_columns_best_other_group,
    " (margin ", sprintf("%.3f", bee_rows_vs_fly_columns_margin), "); ",
    "fly-row best other=", fly_rows_vs_bee_columns_best_other_group,
    " (margin ", sprintf("%.3f", fly_rows_vs_bee_columns_margin), ")."
  )) %>%
  pull(line)

writeLines(c(
  "# 05 MetaNeighborUS 统计证据",
  "",
  "本目录只报告 7 个共有标签在共同 1:1 直系同源基因上的",
  "MetaNeighborUS 转录组对应关系。这里不再单独定义最终证据等级、细胞类型",
  "同源等级或下游使用建议；这些判断统一由 04.Cross_Species_Homology_Audit",
  "结合标签本体、pseudobulk、深度和 label transfer 结果给出。",
  "",
  "## 方法",
  "",
  paste0("- MetaNeighbor v", as.character(packageVersion("MetaNeighbor")),
         "，调用 `MetaNeighbor::MetaNeighborUS()`。"),
  paste0("- 共同 1:1 直系同源基因：",
         length(shared_genes), " 个，由本目录两个注释对象的基因符号交集得到",
         "（`results/tables/shared_genes.txt`）；MetaNeighbor 使用 ",
         length(readLines(file.path(TABLE_DIR, "metaneighbor_gene_set.txt"))),
         " 个 top-marker/canonical 可变基因。"),
  paste0("- 每个标签 ", N_PSEUDO_CELLS, " 个 pseudo-cell，每个合并 ",
         CELLS_PER_PSEUDO_CELL, " 个细胞；CP10K + log1p 后输入 `MetaNeighborUS()`。"),
  paste0("- 重复 ", N_METANEIGHBOR_REPS, " 次独立 pseudo-cell 划分；报告均值和 SD。"),
  "- `fast_version = TRUE`、`node_degree_normalization = TRUE`、",
  "  `one_vs_best = FALSE`、`symmetric_output = TRUE`。",
  "",
  "## MetaNeighbor 结果",
  "",
  result_table,
  "",
  "### 匹配标签不是最佳匹配的类别",
  "",
  if (length(discordant_lines)) discordant_lines else "- 无。",
  "",
  "## 解释边界",
  "",
  "- AUROC 衡量 label-level transcriptional correspondence，不是完整细胞类型同源、",
  "  功能保守或发育谱系相同的证明。",
  "- `symmetric_output = TRUE` 后矩阵对称；bee-row 与 fly-row 是同一矩阵的两个读取方向。",
  "- marker 与 AUROC 使用同一批数据，AUROC 不是 held-out 泛化准确率。",
  "- 本目录不给出 main/sensitivity/context-only 分类。最终用途见：",
  "  `04.Cross_Species_Homology_Audit/results/tables/final_cross_species_use.csv`。",
  "",
  "## 主要文件",
  "",
  "- `results/tables/metaneighbor_us_14x14_mean.csv`",
  "- `results/tables/metaneighbor_us_7x7_bee_fly_mean.csv`",
  "- `results/tables/metaneighbor_us_7x7_bee_fly_sd.csv`",
  "- `results/tables/metaneighbor_us_summary.csv`",
  "- `results/tables/metaneighbor_us_replicates_long.csv`",
  "- `results/tables/shared_genes.txt`",
  "- `results/rds/metaneighbor_us_replicates.rds`",
  "- `results/figures/Figure2A_metaneighbor_us_cross_species_auroc.png`",
  "- `results/figures/Figure2C_matched_auroc_across_replicates.png`"
), file.path(OUT_DIR, "RESULTS_CN.md"))

msg("MetaNeighbor visualisation finished")