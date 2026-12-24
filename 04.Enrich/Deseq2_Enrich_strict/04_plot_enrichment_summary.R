suppressPackageStartupMessages({
  library(AnnotationDbi)
  library(org.Dm.eg.db)
  library(clusterProfiler)
  library(enrichplot)
  library(data.table)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(tibble)
  library(patchwork)
  library(ggrepel)
  library(scales)
  library(DESeq2)
})

# =========================================================
# 0. 路径与通用设置
# =========================================================

root_dir <- path.expand("~/SIBE/final_vision/04.Enrich/Deseq2_Enrich_strict")
out_dir <- file.path(root_dir, "04")
data_dir <- file.path(out_dir, "data")
fig_dir <- file.path(out_dir, "figures")
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

# 与 01/02 一致的入选阈值：ORA 为 nominal p < 0.05；
# GSEA 需同时满足 |NES| >= 1、nominal p < 0.05、BH FDR <= 0.25。
# 绘图时点大小/填充映射改为 FDR（不再用 nominal p），不额外用 FDR 剔除点。
p_cutoff   <- 0.05
fdr_cutoff <- 0.25
nes_cutoff <- 1

ora_go_file <- file.path(root_dir, "01/GO/ALL_GO_ORA_summary.csv")
ora_kegg_file <- file.path(root_dir, "01/KEGG/ALL_KEGG_summary.csv")
gsea_file <- file.path(root_dir, "02/ALL_GSEA_significant_summary.csv")
glia_dds_file <- path.expand(
  "~/SIBE/final_vision/03.DEG/Deseq2/01_output_basic/Glia/DESeq2_dds.rds"
)

cell_types <- c( "Glia", "Kenyon", "Monoaminergic", "OPN", "fru","Cholinergic", "GABAergic")

cell_pal <- c(
  "Glia" = "#A8D5BA",
  "Kenyon" = "#9CC3E0",
  "Monoaminergic" = "#D73027",
  "OPN" = "#3789C3",
  "fru" = "#FF7F00",
  "Cholinergic" = "#AA2F46",
  "GABAergic" = "#F4DDA4")

dir_pal <- c(
  "Drosophila higher" = "#2166AC",
  "Honeybee higher" = "#B2182B"
)

theme_nature <- function(base_size = 9) {
  theme_classic(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold", size = base_size + 1),
      plot.subtitle = element_text(size = base_size - 1, colour = "grey30"),
      axis.text = element_text(colour = "black"),
      axis.title = element_text(colour = "black"),
      legend.title = element_text(size = base_size - 1),
      legend.text = element_text(size = base_size - 1),
      strip.background = element_rect(fill = "grey95", colour = NA),
      strip.text = element_text(face = "bold", size = base_size - 1)
    )
}

theme_heat <- function(base_size = 9) {
  theme_minimal(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold", size = base_size + 1),
      axis.text = element_text(colour = "black"),
      axis.title = element_blank(),
      panel.grid = element_blank(),
      strip.background = element_rect(fill = "grey95", colour = NA),
      strip.text = element_text(face = "bold", size = base_size - 1),
      legend.title = element_text(size = base_size - 1),
      legend.text = element_text(size = base_size - 1)
    )
}

save_panel <- function(plot, name, width, height) {
  ggsave(
    file.path(fig_dir, paste0(name, ".pdf")),
    plot = plot, width = width, height = height, units = "in", bg = "white"
  )
}

wrap_term <- function(x, width = 30) {
  stringr::str_wrap(x, width = width)
}

# =========================================================
# 1. 读取富集结果（阈值与 01/02 一致；绘图显著性改用 FDR）
# =========================================================

ora_go <- read.csv(ora_go_file, stringsAsFactors = FALSE, check.names = FALSE)
ora_kegg <- read.csv(ora_kegg_file, stringsAsFactors = FALSE, check.names = FALSE)
gsea_all <- read.csv(gsea_file, stringsAsFactors = FALSE, check.names = FALSE)

ora_go <- ora_go %>%
  dplyr::filter(Ontology == "BP", pvalue < p_cutoff)
ora_kegg <- ora_kegg %>%
  dplyr::filter(pvalue < p_cutoff)

# GSEA 与 01/02 同阈值：|NES| >= 1、p < 0.05、FDR <= 0.25
gsea_all <- gsea_all %>%
  dplyr::filter(
    pvalue < p_cutoff,
    p.adjust <= fdr_cutoff,
    abs(NES) >= nes_cutoff
  )

strict_pattern <- paste(
  "nucle", "cytosol", "cytoplasm", "ribosom", "mitochondri",
  "translat", "RNA", "DNA", "chromosom", "chromatin", "spliceosom",
  "proteasom", "respiratory", "oxidative phosphorylation",
  "tricarboxylic", "\\bTCA\\b", "aminoacyl", "amino acid activation",
  "protein targeting to ER", "protein localization to endoplasmic reticulum",
  "establishment of protein localization to endoplasmic reticulum",
  "SRP-dependent", "ERAD", "mitophagy", "spindle", "mitotic",
  "meiotic", "cell cycle", "organelle fission", "cytokinesis",
  "double-strand break", "recombination", "Fanconi", "mismatch repair",
  "base excision", "nucleotide excision", "non-homologous end-joining",
  "chaperone", "folding", "ubiquitin", "histone", "chromatid", 
  "kinetochore", "telomere", "replication", "proteasome",
  sep = "|"
)

gsea_go <- gsea_all %>%
  dplyr::filter(
    Collection == "GO_BP", 
    pvalue < 0.05,
    !grepl(strict_pattern, Description, ignore.case = TRUE)
  )

gsea_kegg <- gsea_all %>%
  dplyr::filter(
    Collection == "KEGG", 
    pvalue < 0.05,
    !grepl(strict_pattern, Description, ignore.case = TRUE)
  )

# =========================================================
# 2. 共享 GO-BP 条目点图（ORA | GSEA 双分面 + 层次聚类 + 无黑圈）
# =========================================================

go_terms <- c(
  "nervous system process",
  "neurogenesis",
  "neuron differentiation",
  "axonogenesis",
  "axon guidance",
  "synapse organization",
  "cell adhesion",
  "ATP synthesis coupled electron transport",
  "aerobic electron transport chain",
  "microtubule polymerization",
  "glycolipid metabolic process",
  "axonal transport",
  "ensheathment of neurons",
  "organelle transport along microtubule"
)

go_ora_tmp <- ora_go %>%
  dplyr::filter(Description %in% go_terms) %>%
  dplyr::transmute(
    Term = Description,
    CellType,
    ORA_Pval = pvalue,
    ORA_FDR = p.adjust,
    ORA_FE = FoldEnrichment,
    ORA_Direction = Direction
  )

go_gsea_tmp <- gsea_go %>%
  dplyr::filter(Description %in% go_terms) %>%
  dplyr::transmute(
    Term = Description,
    CellType,
    GSEA_Pval = pvalue,
    GSEA_FDR = p.adjust,
    NES
  )

go_grid <- expand.grid(
  Term = go_terms,
  CellType = cell_types,
  stringsAsFactors = FALSE
) %>%
  dplyr::left_join(go_ora_tmp, by = c("Term", "CellType")) %>%
  dplyr::left_join(go_gsea_tmp, by = c("Term", "CellType")) %>%
  dplyr::mutate(
    ORA_sig = !is.na(ORA_Pval) & ORA_Pval < p_cutoff,
    GSEA_sig = !is.na(GSEA_Pval) & GSEA_Pval < p_cutoff &
      !is.na(GSEA_FDR) & GSEA_FDR <= fdr_cutoff & abs(NES) >= nes_cutoff,
    Term = factor(Term, levels = go_terms),
    CellType = factor(CellType, levels = cell_types)
  )

write.csv(
  go_grid,
  file.path(data_dir, "panel_A_GO_dotplot_data.csv"),
  row.names = FALSE
)

row_mat <- go_grid %>%
  dplyr::mutate(
    Effect = dplyr::case_when(
      GSEA_sig ~ NES,
      ORA_sig  ~ sign(ifelse(ORA_Direction == "down", -1, 1)) * log2(ORA_FE),
      TRUE     ~ 0
    )
  ) %>%
  dplyr::select(Term, CellType, Effect) %>%
  tidyr::pivot_wider(names_from = CellType, values_from = Effect, values_fill = 0) %>%
  tibble::column_to_rownames("Term") %>%
  as.matrix()

row_hc  <- hclust(dist(row_mat), method = "complete")
row_ord <- rownames(row_mat)[row_hc$order]

go_long <- go_grid %>%
  tidyr::pivot_longer(
    cols = c(ORA_Pval, GSEA_Pval, ORA_FDR, GSEA_FDR),
    names_to = c("Method", ".value"),
    names_pattern = "(ORA|GSEA)_(Pval|FDR)"
  ) %>%
  dplyr::mutate(
    Method = factor(Method, levels = c("ORA", "GSEA")),
    Effect = dplyr::case_when(
      Method == "ORA"  ~ sign(ifelse(ORA_Direction == "down", -1, 1)) * log2(ORA_FE),
      Method == "GSEA" ~ NES
    ),
    Sig = !is.na(Pval) & Pval < p_cutoff &
      (Method == "ORA" | (!is.na(FDR) & FDR <= fdr_cutoff & abs(Effect) >= nes_cutoff)),
    Term = factor(Term, levels = go_terms),
    CellType = factor(CellType, levels = cell_types)
  )

pA <- ggplot(go_long, aes(x = CellType, y = Term)) +
  geom_point(
    data = dplyr::filter(go_long, !Sig),
    colour = "grey85", size = 1.2
  ) +
  geom_point(
    data = dplyr::filter(go_long, Sig),
    aes(colour = Effect, size = -log10(FDR))
  ) +
  facet_wrap(~ Method, nrow = 1) +
  scale_colour_gradient2(
    low = "#2166AC", mid = "white", high = "#B2182B",
    midpoint = 0, na.value = "grey85",
    name = "Effect\n(ORA: signed log2 FE;\nGSEA: NES)"
  ) +
  scale_size_continuous(
    range = c(2, 6), name = expression(-log[10]("FDR (BH)"))
  ) +
  scale_x_discrete(limits = cell_types) +
  scale_y_discrete(
    limits = rev(row_ord),
    labels = function(x) wrap_term(x, 40)
  ) +
  labs(
    x = NULL, y = NULL,
    title = "Representative neuronal/synaptic GO-BP terms",
    subtitle = paste(
      "Coloured points: ORA nominal p < 0.05;",
      "GSEA p < 0.05 & FDR <= 0.25 & |NES| >= 1; grey: not significant.",
      "Colour encodes direction (blue: Dmel higher / down; red: Bee higher / up);",
      "point size encodes -log10(BH FDR).",
      "Effect magnitudes are not directly comparable across ORA and GSEA panels.",
      "Rows ordered by hierarchical clustering (complete linkage).",
      sep = "\n"
    )
  ) +
  theme_nature(9) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid.major = element_line(colour = "grey95", linewidth = 0.25)
  )

save_panel(pA, "GO_dotplot_ORA_GSEA", 7, 10)


# =========================================================
# 4. 选定非区室通路双列点图（纯 KEGG，无 GO 条目）
# =========================================================

kegg_terms <- c(
  "TGF-beta signaling pathway",
  "Hippo signaling pathway - fly",
  "Neuroactive ligand signaling",
  "Efferocytosis",
  "Glycerophospholipid metabolism",
  "Wnt signaling pathway",
  "Cadherin signaling",
  "MAPK signaling pathway - fly",
  "One carbon pool by folate",
  "N-Glycan biosynthesis",
  "Fatty acid metabolism",
  "Integrated stress response (ISR) signaling pathway"
)

pathway_levels <- kegg_terms

pathway_label <- c(
  "TGF-beta signaling pathway" = "TGF-beta signaling",
  "Hippo signaling pathway - fly" = "Hippo signaling",
  "Neuroactive ligand signaling" = "Neuroactive ligand signaling",
  "Efferocytosis" = "Efferocytosis",
  "Glycerophospholipid metabolism" = "Glycerophospholipid metabolism",
  "Wnt signaling pathway" = "Wnt signaling",
  "Cadherin signaling" = "Cadherin signaling",
  "MAPK signaling pathway - fly" = "MAPK signaling",
  "One carbon pool by folate" = "One carbon pool by folate",
  "N-Glycan biosynthesis" = "N-Glycan biosynthesis",
  "Fatty acid metabolism" = "Fatty acid metabolism",
  "Integrated stress response (ISR) signaling pathway" = "ISR signaling"
)

ora_path <- ora_kegg %>%
  dplyr::filter(Description %in% kegg_terms) %>%
  dplyr::transmute(
    Pathway = Description,
    CellType,
    ORA_Pval = pvalue,
    ORA_FDR = p.adjust,
    ORA_FE = FoldEnrichment,
    ORA_Direction = Direction
  )

gsea_path <- gsea_kegg %>%
  dplyr::filter(Description %in% kegg_terms) %>%
  dplyr::transmute(
    Pathway = Description,
    CellType,
    GSEA_Pval = pvalue,
    GSEA_FDR = p.adjust,
    NES
  )

path_grid <- expand.grid(
  Pathway = pathway_levels,
  CellType = cell_types,
  Method = c("ORA", "GSEA"),
  stringsAsFactors = FALSE
) %>%
  dplyr::left_join(ora_path, by = c("Pathway", "CellType")) %>%
  dplyr::left_join(gsea_path, by = c("Pathway", "CellType")) %>%
  dplyr::mutate(
    Pval = ifelse(Method == "ORA", ORA_Pval, GSEA_Pval),
    FDR  = ifelse(Method == "ORA", ORA_FDR, GSEA_FDR),
    Effect = ifelse(
      Method == "ORA",
      ifelse(ORA_Direction == "down", -1, 1) * log2(ORA_FE),
      NES
    ),
    Sig = !is.na(Pval) & Pval < p_cutoff &
      (Method == "ORA" | (!is.na(FDR) & FDR <= fdr_cutoff & abs(Effect) >= nes_cutoff)),
    Pathway = factor(Pathway, levels = pathway_levels),
    CellType = factor(CellType, levels = cell_types),
    Method = factor(Method, levels = c("ORA", "GSEA"))
  )

write.csv(
  path_grid,
  file.path(data_dir, "panel_C_KEGG_dotplot_data.csv"),
  row.names = FALSE
)

pC <- ggplot(path_grid, aes(x = CellType, y = Pathway)) +
  geom_point(
    data = dplyr::filter(path_grid, !Sig),
    colour = "grey85", size = 1.2
  ) +
  geom_point(
    data = dplyr::filter(path_grid, Sig),
    aes(colour = Effect, size = -log10(FDR))
  ) +
  facet_wrap(~ Method, nrow = 1) +
  scale_colour_gradient2(
    low = "#2166AC", mid = "white", high = "#B2182B",
    midpoint = 0, na.value = "grey85",
    name = "Effect\n(ORA: signed log2 FE;\nGSEA: NES)"
  ) +
  scale_size_continuous(
    range = c(2, 6), name = expression(-log[10]("FDR (BH)"))
  ) +
  scale_x_discrete(limits = cell_types) +
  scale_y_discrete(
    limits = rev(pathway_levels),
    labels = function(x) {
      labels_out <- unname(pathway_label[x])
      labels_out[is.na(labels_out)] <- x[is.na(labels_out)]
      wrap_term(labels_out, 40)
    }
  ) +
  labs(
    x = NULL, y = NULL,
    title = "Selected non-compartment KEGG pathways",
    subtitle = paste(
      "Coloured points: ORA nominal p < 0.05;",
      "GSEA p < 0.05 & FDR <= 0.25 & |NES| >= 1; grey: not significant.",
      "Colour encodes direction (blue: Dmel higher / down; red: Bee higher / up);",
      "point size encodes -log10(BH FDR).",
      "Effect magnitudes are not directly comparable across ORA and GSEA panels.",
      sep = "\n"
    )
  ) +
  theme_nature(9) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid.major = element_line(colour = "grey95", linewidth = 0.25)
  )

save_panel(pC, "KEGG_dotplot", 10.5, 9)

# =========================================================
# 5. Glia 候选通路基因 pseudobulk 热图
# =========================================================

glia_dds <- readRDS(glia_dds_file)
glia_vst <- DESeq2::vst(glia_dds, blind = TRUE)
glia_expr <- SummarizedExperiment::assay(glia_vst)

sample_df <- data.frame(
  Sample = colnames(glia_expr),
  Species = as.character(SummarizedExperiment::colData(glia_dds)$Species),
  stringsAsFactors = FALSE
) %>%
  dplyr::mutate(
    Species = factor(Species, levels = c("Drosophila", "Honeybee")),
    SampleNum = as.integer(gsub("[^0-9]", "", Sample)),
    Label = ifelse(
      Species == "Drosophila",
      paste0("Dmel_", SampleNum),
      paste0("Bee_", SampleNum)
    )
  ) %>%
  dplyr::arrange(Species, SampleNum)

sample_order  <- sample_df$Sample
sample_labels <- setNames(sample_df$Label, sample_df$Sample)
n_dmel        <- sum(sample_df$Species == "Drosophila")

core_pathways <- c(
  "TGF-beta signaling pathway",
  "Hippo signaling pathway - fly",
  "MAPK signaling pathway - fly",
  "Wnt signaling pathway",
  "Cadherin signaling",
  "Neuroactive ligand signaling",
  "Efferocytosis",
  "Glycerophospholipid metabolism"
)

core_pathway_label <- c(
  "TGF-beta signaling pathway" = "TGF-beta signaling",
  "Hippo signaling pathway - fly" = "Hippo signaling",
  "MAPK signaling pathway - fly" = "MAPK signaling",
  "Wnt signaling pathway" = "Wnt signaling",
  "Cadherin signaling" = "Cadherin signaling",
  "Neuroactive ligand signaling" = "Neuroactive ligand signaling",
  "Efferocytosis" = "Efferocytosis",
  "Glycerophospholipid metabolism" = "Glycerophospholipid metabolism"
)

split_genes <- function(x, n = 5) {
  if (is.na(x) || x == "") return(character(0))
  genes <- unique(stringr::str_split(x, "/")[[1]])
  genes <- genes[genes != ""]
  head(genes, n)
}

match_symbols <- function(x, available) {
  idx <- match(toupper(x), toupper(available))
  out <- available[idx]
  unique(out[!is.na(out)])
}

get_genes_for_pathway <- function(pathway, celltype = "Glia", n = 5) {
  if (pathway == "Ensheathment of neurons (GO)") {
    row <- gsea_go %>%
      dplyr::filter(CellType == celltype, Description == "ensheathment of neurons")
    return(list(genes = split_genes(row$core_enrichment, n),
                source = "GSEA leading edge"))
  }
  if (pathway == "Glycerophospholipid metabolism") {
    row <- ora_kegg %>%
      dplyr::filter(CellType == celltype, Description == pathway)
    if (nrow(row) > 0 && !is.na(row$geneID[1]) && row$geneID[1] != "") {
      return(list(genes = split_genes(row$geneID, n), source = "ORA genes"))
    }
  }
  row <- gsea_kegg %>%
    dplyr::filter(CellType == celltype, Description == pathway)
  if (nrow(row) > 0 && !is.na(row$core_enrichment[1]) && row$core_enrichment[1] != "") {
    return(list(genes = split_genes(row$core_enrichment, n),
                source = "GSEA leading edge"))
  }
  row <- ora_kegg %>%
    dplyr::filter(CellType == celltype, Description == pathway)
  if (nrow(row) > 0 && !is.na(row$geneID[1]) && row$geneID[1] != "") {
    return(list(genes = split_genes(row$geneID, n), source = "ORA genes"))
  }
  list(genes = character(0), source = NA_character_)
}

heat_rows <- list()

for (pathway in core_pathways) {
  res   <- get_genes_for_pathway(pathway, "Glia", n = 5)
  genes <- match_symbols(res$genes, rownames(glia_expr))
  genes <- head(genes, 5)
  
  if (length(genes) == 0) {
    warning("No genes found for pathway: ", pathway)
    next
  }
  
  for (gene in genes) {
    values <- as.numeric(glia_expr[gene, sample_order])
    z <- (values - mean(values)) / stats::sd(values)
    z[!is.finite(z)] <- 0
    heat_rows[[length(heat_rows) + 1]] <- data.frame(
      Pathway      = pathway,
      PathwayLabel = unname(core_pathway_label[pathway]),
      Gene         = gene,
      Sample       = sample_order,
      Z            = z,
      Source       = res$source,
      stringsAsFactors = FALSE
    )
  }
}

heat_df <- dplyr::bind_rows(heat_rows) %>%
  dplyr::mutate(
    Pathway = factor(Pathway, levels = core_pathways),
    Sample  = factor(Sample, levels = sample_order)
  )

write.csv(
  heat_df,
  file.path(data_dir, "panel_D_Glia_heatmap_data.csv"),
  row.names = FALSE
)

pD <- ggplot(heat_df, aes(x = Sample, y = Gene, fill = Z)) +
  geom_tile(colour = "white", linewidth = 0.25) +
  geom_vline(
    xintercept = n_dmel + 0.5,
    linetype = 2, colour = "grey35", linewidth = 0.35
  ) +
  facet_grid(PathwayLabel ~ ., scales = "free_y", space = "free_y") +
  scale_fill_gradient2(
    low = "#2166AC", mid = "white", high = "#B2182B",
    midpoint = 0, name = "Row z-score"
  ) +
  scale_x_discrete(
    limits = sample_order,
    labels = function(x) unname(sample_labels[x])
  ) +
  labs(
    x = NULL, y = NULL,
    title = "Glia pathway genes",
    subtitle = paste(
      "VST pseudobulk expression; Drosophila | Honeybee.",
      "Genes from GSEA leading edge (or ORA gene list for Glycerophospholipid metabolism)."
    )
  ) +
  theme_heat(8.5) +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6.5),
    axis.text.y = element_text(size = 6.5),
    strip.text.y = element_text(angle = 0, hjust = 0, size = 7)
  )

save_panel(pD, "Glia_heatmap", 10, 6)

# =========================================================
# 5b. Glia 核心 KEGG 通路（8 条）的 GSEA 富集曲线
# =========================================================

if (!requireNamespace("enrichplot", quietly = TRUE)) {
  stop("请先安装 enrichplot：BiocManager::install('enrichplot')")
}
library(enrichplot)

core_go_terms   <- "Ensheathment of neurons (GO)"
core_kegg_terms <- setdiff(core_pathways, core_go_terms)

glia_gsea_kegg_rds <- file.path(
  root_dir, "02", "KEGG", make.names("Glia"),
  paste0("GSEA_KEGG_", make.names("Glia"), ".rds")
)

find_core_ids <- function(gsea_res, target_descriptions) {
  res_df <- as.data.frame(gsea_res)
  res_df$Term <- ifelse(
    is.na(res_df$Description) | res_df$Description == "",
    res_df$ID, res_df$Description
  )
  ids <- res_df$ID[res_df$Term %in% target_descriptions]
  ids <- ids[ids %in% names(gsea_res@geneSets)]
  ids
}

if (file.exists(glia_gsea_kegg_rds)) {
  glia_gsea_kegg_res <- readRDS(glia_gsea_kegg_rds)
  
  kegg_ids <- find_core_ids(glia_gsea_kegg_res, core_kegg_terms)
  
  if (length(kegg_ids) > 0) {
    n_ids    <- length(kegg_ids)
    half_idx <- ceiling(n_ids / 2)
    
    ids_part1 <- kegg_ids[1:half_idx]
    ids_part2 <- kegg_ids[(half_idx + 1):n_ids]
    
    if (length(ids_part1) > 0) {
      p_curve_part1 <- gseaplot2(
        glia_gsea_kegg_res,
        geneSetID    = ids_part1,
        pvalue_table = FALSE,
        title = paste0(
          "Glia | KEGG GSEA curves (part 1, n = ", 
          length(ids_part1), ")"
        )
      )
      
      save_panel(
        p_curve_part1,
        "Glia_GSEA_curve_core_KEGG_part1",
        8, 6
      )
    }
    
    if (length(ids_part2) > 0) {
      p_curve_part2 <- gseaplot2(
        glia_gsea_kegg_res,
        geneSetID    = ids_part2,
        pvalue_table = FALSE,
        title = paste0(
          "Glia | KEGG GSEA curves (part 2, n = ", 
          length(ids_part2), ")"
        )
      )
      
      save_panel(
        p_curve_part2,
        "Glia_GSEA_curve_core_KEGG_part2",
        8, 6
      )
    }
    
  } else {
    warning("core_pathways 的 KEGG 通路在 .rds 里一个都没匹配到，跳过 KEGG 曲线")
  }
} else {
  warning("未找到 KEGG GSEA 结果文件：", glia_gsea_kegg_rds)
}

# =========================================================
# 6. 非区室 KEGG 全景热图
# =========================================================

compartment_pattern <- paste(
  "nucle", "cytosol", "cytoplasm", "ribosom", "mitochondri",
  "translat", "RNA", "DNA", "chromosom", "chromatin", "spliceosom",
  "proteasom", "respiratory", "oxidative phosphorylation",
  "tricarboxylic", "\\bTCA\\b", "aminoacyl", "amino acid activation",
  "protein targeting to ER", "protein localization to endoplasmic reticulum",
  "establishment of protein localization to endoplasmic reticulum",
  "SRP-dependent", "ERAD", "mitophagy", "spindle", "mitotic",
  "meiotic", "cell cycle", "organelle fission", "cytokinesis",
  "double-strand break", "recombination", "Fanconi", "mismatch repair",
  "base excision", "nucleotide excision", "non-homologous end-joining",
  sep = "|"
)

ora_kegg_nc <- ora_kegg %>%
  dplyr::filter(!grepl(compartment_pattern, Description, ignore.case = TRUE))
gsea_kegg_nc <- gsea_kegg %>%
  dplyr::filter(!grepl(compartment_pattern, Description, ignore.case = TRUE))

kegg_nc_terms <- union(ora_kegg_nc$Description, gsea_kegg_nc$Description)

term_freq <- table(c(ora_kegg_nc$Description, gsea_kegg_nc$Description))
kegg_nc_terms <- names(sort(term_freq, decreasing = TRUE))

kegg_nc_label <- c(
  "MAPK signaling pathway - fly" = "MAPK signaling",
  "Neuroactive ligand signaling" = "Neuroactive ligand signaling",
  "Wnt signaling pathway" = "Wnt signaling",
  "TGF-beta signaling pathway" = "TGF-beta signaling",
  "Cadherin signaling" = "Cadherin signaling",
  "Dorso-ventral axis formation" = "Dorso-ventral axis formation",
  "Efferocytosis" = "Efferocytosis",
  "Glycerophospholipid metabolism" = "Glycerophospholipid metabolism",
  "Hippo signaling pathway - fly" = "Hippo signaling",
  "Neuroactive ligand-receptor interaction" = "Neuroactive ligand-receptor interaction",
  "Carbon metabolism" = "Carbon metabolism",
  "Hedgehog signaling pathway - fly" = "Hedgehog signaling",
  "IgSF CAM signaling" = "IgSF CAM signaling",
  "Phosphatidylinositol signaling system" = "Phosphatidylinositol signaling",
  "Polycomb repressive complex" = "Polycomb repressive complex",
  "Valine, leucine and isoleucine degradation" = "Val/Leu/Ile degradation",
  "One carbon pool by folate" = "One carbon pool by folate",
  "Sulfur relay system" = "Sulfur relay system",
  "dme00790" = "Folate biosynthesis",
  "dme04711" = "Circadian entrainment",
  "N-Glycan biosynthesis" = "N-Glycan biosynthesis",
  "Fatty acid metabolism" = "Fatty acid metabolism",
  "Selenocompound metabolism" = "Selenocompound metabolism",
  "Protein export" = "Protein export",
  "Integrated stress response (ISR) signaling pathway" = "ISR signaling",
  "beta-Alanine metabolism" = "beta-Alanine metabolism"
)

ora_nc_tmp <- ora_kegg_nc %>%
  dplyr::transmute(
    Pathway = Description,
    CellType,
    Method = "ORA",
    Pval = pvalue,
    FDR = p.adjust,
    Effect = ifelse(Direction == "down", -1, 1) * log2(FoldEnrichment)
  )

gsea_nc_tmp <- gsea_kegg_nc %>%
  dplyr::transmute(
    Pathway = Description,
    CellType,
    Method = "GSEA",
    Pval = pvalue,
    FDR = p.adjust,
    Effect = NES
  )

kegg_nc_grid <- expand.grid(
  Pathway = kegg_nc_terms,
  CellType = cell_types,
  Method = c("ORA", "GSEA"),
  stringsAsFactors = FALSE
) %>%
  dplyr::left_join(ora_nc_tmp, by = c("Pathway", "CellType", "Method")) %>%
  dplyr::left_join(
    gsea_nc_tmp,
    by = c("Pathway", "CellType", "Method"),
    suffix = c("", ".drop")
  ) %>%
  dplyr::mutate(
    Pval = coalesce(Pval, Pval.drop),
    FDR = coalesce(FDR, FDR.drop),
    Effect = coalesce(Effect, Effect.drop),
    Sig = !is.na(Pval) & Pval < p_cutoff &
      (Method == "ORA" | (!is.na(FDR) & FDR <= fdr_cutoff & abs(Effect) >= nes_cutoff)),
    EffectPlot = ifelse(Sig, Effect, NA_real_),
    Pathway = factor(Pathway, levels = kegg_nc_terms),
    CellType = factor(CellType, levels = cell_types),
    Method = factor(Method, levels = c("ORA", "GSEA"))
  )

write.csv(
  kegg_nc_grid,
  file.path(data_dir, "panel_E_KEGG_landscape_data.csv"),
  row.names = FALSE
)

pE <- ggplot(kegg_nc_grid, aes(x = CellType, y = Pathway, fill = EffectPlot)) +
  geom_tile(colour = "white", linewidth = 1) +
  facet_wrap(~ Method, nrow = 1) +
  scale_fill_gradient2(
    low = "#2166AC", mid = "white", high = "#B2182B",
    midpoint = 0, na.value = "grey92",
    name = "Effect\n(ORA: signed log2 FE;\nGSEA: NES)"
  ) +
  scale_x_discrete(limits = cell_types) +
  scale_y_discrete(
    limits = rev(kegg_nc_terms),
    labels = function(x) {
      labels_out <- kegg_nc_label[x]
      labels_out[is.na(labels_out)] <- x[is.na(labels_out)]
      wrap_term(labels_out, 40)
    }
  ) +
  labs(
    x = NULL, y = NULL,
    title = "Non-compartment KEGG landscape",
    subtitle = paste(
      "Coloured cells: ORA nominal p < 0.05;",
      "GSEA p < 0.05 & FDR <= 0.25 & |NES| >= 1; grey: not significant",
      sep = "\n"
    )
  ) +
  theme_heat(8.5) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

save_panel(pE, "KEGG_landscape", 12, 8)


# =========================================================
# 8. KEGG 通路方法支持矩阵
# =========================================================

support_grid <- expand.grid(
  Pathway = kegg_nc_terms,
  CellType = cell_types,
  stringsAsFactors = FALSE
)

ora_support <- ora_kegg_nc %>%
  dplyr::transmute(
    Pathway = Description,
    CellType,
    ORA_sig = TRUE,
    ORA_direction = Direction
  )

gsea_support <- gsea_kegg_nc %>%
  dplyr::transmute(
    Pathway = Description,
    CellType,
    GSEA_sig = TRUE,
    GSEA_direction = ifelse(NES > 0, "up", "down")
  )

support_grid <- support_grid %>%
  dplyr::left_join(ora_support, by = c("Pathway", "CellType")) %>%
  dplyr::left_join(gsea_support, by = c("Pathway", "CellType")) %>%
  dplyr::mutate(
    ORA_sig = !is.na(ORA_sig),
    GSEA_sig = !is.na(GSEA_sig),
    Support = dplyr::case_when(
      ORA_sig & GSEA_sig & ORA_direction == GSEA_direction ~ "Both",
      ORA_sig & GSEA_sig & ORA_direction != GSEA_direction ~ "Discordant",
      ORA_sig & !GSEA_sig ~ "ORA only",
      !ORA_sig & GSEA_sig ~ "GSEA only",
      TRUE ~ "None"
    ),
    Support = factor(
      Support,
      levels = c("Both", "ORA only", "GSEA only", "Discordant", "None")
    ),
    SupportLabel = dplyr::case_when(
      Support == "Both" ~ "B",
      Support == "ORA only" ~ "O",
      Support == "GSEA only" ~ "G",
      Support == "Discordant" ~ "D",
      TRUE ~ ""
    ),
    Pathway = factor(Pathway, levels = kegg_nc_terms),
    CellType = factor(CellType, levels = cell_types)
  )

write.csv(
  support_grid,
  file.path(data_dir, "panel_G_KEGG_support_data.csv"),
  row.names = FALSE
)

pG <- ggplot(support_grid, aes(x = CellType, y = Pathway, fill = Support)) +
  geom_tile(colour = "white", linewidth = 0.45) +
  geom_text(aes(label = SupportLabel), size = 2.4, colour = "white") +
  scale_fill_manual(
    values = c(
      Both       = "#6d8bc3",
      `ORA only` = "#f3e19c",  
      `GSEA only` = "#e9b6be", 
      Discordant = "#009E73", 
      None       = "#EAEAEA"   
    ),
    name = "Support"
  ) +
  scale_x_discrete(limits = cell_types) +
  scale_y_discrete(
    limits = rev(kegg_nc_terms),
    labels = function(x) {
      labels_out <- kegg_nc_label[x]
      labels_out[is.na(labels_out)] <- x[is.na(labels_out)]
      wrap_term(labels_out, 40)
    }
  ) +
  labs(
    x = NULL, y = NULL,
    title = "KEGG pathway support",
    subtitle = "B, both; O, ORA only; G, GSEA only"
  ) +
  theme_heat(8.5) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

save_panel(pG, "KEGG_support", 7, 10)

## =========================================================
# 12. UP / DOWN DEG 的 GO-BP compareCluster + emapplot
# =========================================================
suppressPackageStartupMessages({
  library(data.table)
  library(AnnotationDbi)
  library(org.Dm.eg.db)
  library(clusterProfiler)
  library(enrichplot)
  library(ggplot2)
})

pseudobulk_file <- path.expand(
  "~/SIBE/final_vision/03.DEG/Deseq2/01_output_basic/All_celltypes_DESeq2_pseudobulk.txt"
)
if (!file.exists(pseudobulk_file)) {
  stop("未找到 pseudobulk 结果：", pseudobulk_file)
}

deg_all <- data.table::fread(
  pseudobulk_file,
  sep = "\t",
  header = TRUE,
  data.table = FALSE,
  check.names = FALSE
)

symbol_map <- AnnotationDbi::select(
  org.Dm.eg.db,
  keys = AnnotationDbi::keys(org.Dm.eg.db, keytype = "SYMBOL"),
  columns = "ENTREZID",
  keytype = "SYMBOL"
)

alias_map <- AnnotationDbi::select(
  org.Dm.eg.db,
  keys = AnnotationDbi::keys(org.Dm.eg.db, keytype = "ALIAS"),
  columns = "ENTREZID",
  keytype = "ALIAS"
)

entrez_map <- rbind(
  data.frame(gene = symbol_map$SYMBOL, ENTREZID = symbol_map$ENTREZID,
             stringsAsFactors = FALSE),
  data.frame(gene = alias_map$ALIAS,  ENTREZID = alias_map$ENTREZID,
             stringsAsFactors = FALSE)
)
entrez_map <- entrez_map[!is.na(entrez_map$ENTREZID), , drop = FALSE]
entrez_map$gene_lower <- tolower(entrez_map$gene)
entrez_map <- entrez_map[!duplicated(entrez_map$gene_lower), , drop = FALSE]

enlarge_emapplot_nodes <- function(plot, scale_factor = 3) {
  scatterpie_layer <- which(vapply(
    plot$layers,
    function(layer) {
      !is.null(layer$data) && "pathway_size" %in% colnames(layer$data)
    },
    logical(1)
  ))
  
  if (length(scatterpie_layer) == 0L) {
    return(plot)
  }
  
  layer_index <- scatterpie_layer[1]
  plot$layers[[layer_index]]$data$pathway_size <-
    plot$layers[[layer_index]]$data$pathway_size * scale_factor
  plot
}

adjust_emapplot_labels <- function(plot, text_size = 2.5, nudge_y = -0.5) {
  text_layers <- which(vapply(
    plot$layers,
    function(layer) {
      !is.null(layer$aes_params$label) || "label" %in% names(layer$mapping)
    },
    logical(1)
  ))
  
  if (length(text_layers) == 0L) {
    return(plot)
  }
  
  for (i in text_layers) {
    plot$layers[[i]]$aes_params$size <- text_size
    
    if (inherits(plot$layers[[i]]$geom, "GeomTextRepel")) {
      plot$layers[[i]]$aes_params$nudge_y <- nudge_y
    }
  }
  return(plot)
}

shrink_emapplot_legend <- function(plot,
                                   text_size  = 7,
                                   key_size   = 0.4,
                                   key_width  = 0.4,
                                   key_height = 0.4) {
  plot +
    theme(
      legend.text        = element_text(size = text_size),
      legend.title       = element_text(size = text_size + 1),
      legend.key.size    = unit(key_size, "cm"),
      legend.key.width   = unit(key_width, "cm"),
      legend.key.height  = unit(key_height, "cm"),
      legend.spacing.y   = unit(0.1, "cm"),
      
      legend.position    = "right",
      legend.justification = "right", 
      
      legend.margin      = margin(0, 0, 0, 0, unit = "mm"),
      legend.box.margin  = margin(0, 0, 0, 0, unit = "mm"),
      legend.box.spacing = unit(0, "cm"),
      
      plot.margin        = margin(3, 3, 3, 3, unit = "mm"),
      
      coord = coord_cartesian(clip = "off")
    )
}

# 把 GO 通路名（原本都是小写开头）改成首字母大写
capitalize_terms <- function(terms) {
  terms <- as.character(terms)
  first_char <- toupper(substr(terms, 1, 1))
  paste0(first_char, substring(terms, 2))
}

# emapplot 默认把"节点大小 = 基因数"的图例画在坐标区左下角（scatterpie 的图例层）。
# 因为富集图的坐标跨度很大，那几个圆圈和数字会挤成一团，看不清。
# 这里把该图例层删掉，改用一个标准的大小图例（右上角，圆圈带数字）。
replace_pie_size_legend <- function(plot,
                                    gene_counts,
                                    legend_title = "Gene number",
                                    size_range   = c(3, 10),
                                    n_breaks     = 4) {
  # 先记下饼图层的坐标范围，等下把图例的锚点放在图内，避免把画布撑大
  anchor_x <- 0
  anchor_y <- 0
  for (layer in plot$layers) {
    if (!is.null(layer$data) &&
        all(c("x", "y", "pathway_size") %in% colnames(layer$data))) {
      anchor_x <- stats::median(layer$data$x)
      anchor_y <- stats::median(layer$data$y)
      break
    }
  }

  # 删掉画在左下角的 scatterpie 大小图例层。
  # geom_scatterpie_legend() 一次加三层（圆弧、引线、文字），它们的 data 里都有 maxr 列，
  # 饼图层的 data 里没有这一列，据此区分最稳妥。
  is_pie_legend <- vapply(
    plot$layers,
    function(layer) {
      !is.null(layer$data) && "maxr" %in% colnames(layer$data)
    },
    logical(1)
  )
  if (any(is_pie_legend)) {
    plot$layers <- plot$layers[!is_pie_legend]
  }

  counts <- as.numeric(gene_counts)
  counts <- counts[is.finite(counts)]
  if (length(counts) == 0L) {
    return(plot)
  }

  low_value <- min(counts)
  high_value <- max(counts)
  if (high_value <= low_value) {
    high_value <- low_value + 1
  }
  break_values <- unique(round(seq(low_value, high_value, length.out = n_breaks)))

  # 用一个完全透明的点层来生成大小图例，圆圈的样式在图例里再覆盖
  legend_data <- data.frame(
    dummy_x = anchor_x,
    dummy_y = anchor_y,
    n_genes = counts
  )

  plot +
    geom_point(
      data = legend_data,
      aes(x = dummy_x, y = dummy_y, size = n_genes),
      inherit.aes = FALSE,
      alpha = 0
    ) +
    scale_size_continuous(
      range  = size_range,
      breaks = break_values,
      limits = c(low_value, high_value),
      name   = legend_title
    ) +
    guides(
      size = guide_legend(
        order     = 1,
        keywidth  = grid::unit(1.1, "cm"),
        keyheight = grid::unit(1.1, "cm"),
        override.aes = list(
          alpha  = 1,
          shape  = 21,
          fill   = "grey65",
          colour = "grey25"
        )
      )
    )
}

# =====================================================================
# UP 组
# =====================================================================
deg_up <- deg_all[
  deg_all$Label == "Up" & deg_all$Cell_type %in% cell_types,
  ,
  drop = FALSE
]

deg_up$gene_lower <- tolower(deg_up$Gene)
deg_up <- merge(
  deg_up,
  entrez_map[, c("gene_lower", "ENTREZID")],
  by = "gene_lower",
  all.x = TRUE
)

# 按 cell_types 顺序构建 gene_clusters，避免 split() 的字母序
gene_clusters_up <- lapply(cell_types, function(ct) {
  x <- deg_up$ENTREZID[deg_up$Cell_type == ct]
  unique(x[!is.na(x)])
})
names(gene_clusters_up) <- cell_types
gene_clusters_up <- gene_clusters_up[lengths(gene_clusters_up) > 0L]

if (length(gene_clusters_up) > 0L) {
  set.seed(666)
  go_up <- clusterProfiler::compareCluster(
    geneClusters  = gene_clusters_up,
    fun           = "enrichGO",
    pAdjustMethod = "BH",
    ont           = "BP",
    pvalueCutoff  = 0.05,
    qvalueCutoff  = 0.05,
    OrgDb         = "org.Dm.eg.db"
  )
  
  go_up_table <- as.data.frame(go_up)
  go_up_table <- go_up_table[
    !grepl(strict_pattern, go_up_table$Description, ignore.case = TRUE),
    ,
    drop = FALSE
  ]
  
  # 通路名首字母大写（GO 原始描述是小写开头）
  go_up_table$Description <- capitalize_terms(go_up_table$Description)

  write.csv(
    go_up_table,
    file.path(data_dir, "GO_emapplot_up_compareCluster.csv"),
    row.names = FALSE
  )
  
  if (nrow(go_up_table) > 0L) {
    # 把 Cluster 列转成因子，水平 = cell_types，图例就按这个顺序
    go_up_table$Cluster <- factor(
      go_up_table$Cluster,
      levels = cell_types[cell_types %in% unique(as.character(go_up_table$Cluster))]
    )
    
    go_up@compareClusterResult <- go_up_table
    go_up_sim <- enrichplot::pairwise_termsim(go_up)
    
    p_emap_up <- enrichplot::emapplot(
      go_up_sim,
      showCategory  = 10,
      layout        = "fr",
      label_format  = 30
    ) +
      scale_fill_manual(
        values = cell_pal,
        limits = cell_types,
        drop   = FALSE
      )
    
    p_emap_up <- enlarge_emapplot_nodes(p_emap_up, scale_factor = 3)
    p_emap_up <- adjust_emapplot_labels(p_emap_up, text_size = 2.5, nudge_y = -0.5)
    p_emap_up <- shrink_emapplot_legend(
      p_emap_up,
      text_size = 8,
      key_size  = 0.55,
      key_width = 0.55,
      key_height = 0.55
    )
    p_emap_up <- replace_pie_size_legend(
      p_emap_up,
      gene_counts = tapply(go_up_table$Count, go_up_table$Description, sum)
    )
    
    save_panel(p_emap_up, "GO_emapplot_up", width = 8, height = 6)
  }
}

# =====================================================================
# DOWN 组
# =====================================================================
deg_down <- deg_all[
  deg_all$Label == "Down" & deg_all$Cell_type %in% cell_types,
  ,
  drop = FALSE
]

deg_down$gene_lower <- tolower(deg_down$Gene)
deg_down <- merge(
  deg_down,
  entrez_map[, c("gene_lower", "ENTREZID")],
  by = "gene_lower",
  all.x = TRUE
)

# 按 cell_types 顺序构建 gene_clusters
gene_clusters_down <- lapply(cell_types, function(ct) {
  x <- deg_down$ENTREZID[deg_down$Cell_type == ct]
  unique(x[!is.na(x)])
})
names(gene_clusters_down) <- cell_types
gene_clusters_down <- gene_clusters_down[lengths(gene_clusters_down) > 0L]

if (length(gene_clusters_down) > 0L) {
  set.seed(666)
  go_down <- clusterProfiler::compareCluster(
    geneClusters  = gene_clusters_down,
    fun           = "enrichGO",
    pAdjustMethod = "BH",
    ont           = "BP",
    pvalueCutoff  = 0.05,
    qvalueCutoff  = 0.05,
    OrgDb         = "org.Dm.eg.db"
  )
  
  go_down_table <- as.data.frame(go_down)
  go_down_table <- go_down_table[
    !grepl(strict_pattern, go_down_table$Description, ignore.case = TRUE),
    ,
    drop = FALSE
  ]
  
  # 通路名首字母大写（GO 原始描述是小写开头）
  go_down_table$Description <- capitalize_terms(go_down_table$Description)

  write.csv(
    go_down_table,
    file.path(data_dir, "GO_emapplot_down_compareCluster.csv"),
    row.names = FALSE
  )
  
  if (nrow(go_down_table) > 0L) {
    go_down_table$Cluster <- factor(
      go_down_table$Cluster,
      levels = cell_types[cell_types %in% unique(as.character(go_down_table$Cluster))]
    )
    
    go_down@compareClusterResult <- go_down_table
    go_down_sim <- enrichplot::pairwise_termsim(go_down)
    
    p_emap_down <- enrichplot::emapplot(
      go_down_sim,
      showCategory  = 10,
      layout        = "fr",
      label_format  = 30
    ) +
      scale_fill_manual(
        values = cell_pal,
        limits = cell_types,
        drop   = FALSE
      )
    
    p_emap_down <- enlarge_emapplot_nodes(p_emap_down, scale_factor = 3)
    p_emap_down <- adjust_emapplot_labels(p_emap_down, text_size = 2.5, nudge_y = -0.5)
    p_emap_down <- shrink_emapplot_legend(
      p_emap_down,
      text_size = 8,
      key_size  = 0.55,
      key_width = 0.55,
      key_height = 0.55
    )
    p_emap_down <- replace_pie_size_legend(
      p_emap_down,
      gene_counts = tapply(go_down_table$Count, go_down_table$Description, sum)
    )
    
    save_panel(p_emap_down, "GO_emapplot_down", width = 8, height = 6)
  }
}


## 条形图
suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(stringr); library(grid)
})

ora_go_strict <- ora_go %>%
  dplyr::filter(
    Ontology == "BP",
    pvalue < 0.05,
    !grepl(strict_pattern, Description, ignore.case = TRUE)
  )

target_ct <- c("Glia", "Kenyon")

enrich <- ora_go_strict %>%
  dplyr::filter(CellType %in% target_ct) %>%
  dplyr::group_by(CellType) %>%
  dplyr::slice_min(order_by = pvalue, n = 5, with_ties = FALSE) %>%
  dplyr::ungroup()

if (!"geneID" %in% colnames(enrich)) {
  enrich$geneID <- if ("core_enrichment" %in% colnames(enrich)) enrich$core_enrichment else ""
}

truncate_genes <- function(x, n = 6) {
  v <- strsplit(as.character(x), "[/,]")[[1]]
  v <- v[!is.na(v) & v != ""]
  if (length(v) > n) paste0(paste(v[1:n], collapse = "/"), "/...") else paste(v, collapse = "/")
}
enrich$geneID_short <- vapply(enrich$geneID, truncate_genes, character(1))

dt <- enrich %>%
  dplyr::arrange(CellType, pvalue) %>%
  dplyr::mutate(
    Description = stringr::str_wrap(Description, width = 32),
    label_id    = paste(CellType, Description, sep = " || ")
  )

dt$label_id <- factor(dt$label_id, levels = rev(unique(dt$label_id)))

label_map <- dt %>% dplyr::distinct(label_id, Description, CellType)

ct_pal <- c(Glia = "#6bb9d2", Kenyon = "#d55640")

mytheme <- theme(
  axis.title   = element_text(size = 13),
  axis.text    = element_text(size = 11),
  axis.text.y  = element_blank(),
  axis.ticks.length.y = unit(0, "cm"),
  plot.title   = element_text(size = 13, hjust = 0.5, face = "bold"),
  legend.title = element_text(size = 13),
  legend.text  = element_text(size = 11),
  plot.margin  = margin(t = 5.5, r = 10, l = 5.5, b = 5.5)
)

p <- ggplot(dt, aes(x = -log10(p.adjust), y = label_id, fill = CellType)) +
  scale_fill_manual(values = ct_pal) +
  geom_bar(stat = "identity", width = 0.55, alpha = 0.85) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.02))) +
  labs(
    x = "-log10(FDR, BH)",
    y = "Kenyon                          Glia",
    title = "GO BP enrichment in Glia and Kenyon cells"
  ) +
  geom_text(
    data = label_map,
    aes(x = 0.02, y = label_id, label = Description),
    inherit.aes = FALSE, hjust = 0, vjust = -0.07, size = 3.4
  ) +
  geom_text(
    data = dt,
    aes(x = 0.02, y = label_id, label = geneID_short, colour = CellType),
    hjust = 0, vjust = 3.5, size = 2, show.legend = FALSE
  ) +
  scale_colour_manual(values = ct_pal) +
  theme_classic() + mytheme +
  theme(legend.position = "none")

p <- p + geom_hline(yintercept = 5.5, linetype = "dashed", colour = "grey60")

ggsave(
  filename = file.path(fig_dir, "GOBP_Glia_Kenyon_top5_bar_strict.pdf"),
  plot = p, width = 6.2, height = 4.8, units = "in", bg = "white"
)

