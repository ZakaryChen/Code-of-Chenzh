suppressMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(tibble)
  library(ggplot2)
  library(UpSetR)
})

options(future.globals.maxSize = 50000 * 1024^2)  # 50GB
set.seed(123)

setwd("~/SIBE/final_vision/02.Integration_and_Cell_Annotation/01.Convert")

# ============================================================
# 1. 读入数据
# ============================================================
fly_file      <- "~/SIBE/final_vision/01.orig/Drosophila_fly/Comparative_fly.rds"
bee_file      <- "~/SIBE/final_vision/01.orig/Apis_mellifera_honeybee/Apis_mellifera_honeybee.rds"
ortholog_file <- "mart_export_hb.txt"

data_fly      <- readRDS(fly_file)
data_honeybee <- readRDS(bee_file)


# 2. 读入 ortholog 表

ortho <- read.table(ortholog_file,
                    sep = "\t",
                    header = TRUE,
                    stringsAsFactors = FALSE,
                    quote = "",
                    check.names = FALSE)

colnames(ortho) <- c("bee_gene_id", "bee_gene_name",
                     "fly_gene_id", "fly_gene_name",
                     "homology_type")

# 只保留 1:1 直系同源
ortho_1to1 <- ortho[ortho$homology_type == "ortholog_one2one", ]
ortho_1to1 <- ortho_1to1[ortho_1to1$fly_gene_name != "", ]
ortho_1to1$fly_gene_name <- toupper(ortho_1to1$fly_gene_name)

# ============================================================
# 3. 蜜蜂基因名映射到果蝇基因名
# ============================================================
genes_bee <- rownames(data_honeybee)
names(genes_bee) <- genes_bee

ortho_bee <- ortho_1to1[ortho_1to1$bee_gene_id %in% as.character(genes_bee), ]
dim(ortho_bee)

rownames(ortho_bee) <- ortho_bee$bee_gene_id
genes_bee[rownames(ortho_bee)] <- ortho_bee$fly_gene_name

# 处理重复基因名
dup_bee <- unique(as.character(genes_bee[duplicated(genes_bee)]))
genes_bee[genes_bee %in% dup_bee] <- names(genes_bee[genes_bee %in% dup_bee])

sum(duplicated(genes_bee))

# ============================================================
# 4. 蜜蜂 meta 精简 + 注释映射 + 重建对象
# ============================================================
meta_bee <- data_honeybee@meta.data
meta_bee$Species <- "Honeybee"

# --- 4.1 注释映射表 ---
bee_annotation_map <- c(
  # Kenyon cells
  "Kenyon cells" = "Kenyon cells",
  "non-compact Kenyon cells" = "Kenyon cells",
  "inner-compact Kenyon cells" = "Kenyon cells",
  
  # Projection neurons
  "adPNs" = "Projection neurons",
  "lPNs" = "Projection neurons",
  
  # Pm neurons
  "Pm1/Pm2/Pm3 neurons" = "Pm neurons",
  
  # T neurons
  "T1 neurons" = "T neurons",
  "T4/T5 neurons" = "T neurons",
  
  # Optic lobe neurons
  "Mi1 neurons" = "Optic lobe neurons",
  "C2/C3 neurons" = "Optic lobe neurons",
  "unannotated optic lobe" = "Optic lobe neurons",
  
  # Photoreceptors
  "retinal cells" = "Photoreceptors",
  
  # Cholinergic
  "cholinergic neurons" = "Cholinergic neurons",
  
  # Glia
  "astrocyte-like glia" = "Astrocyte-like glia",
  "cortex glia" = "Cortex glia",
  "perineurial glia" = "Perineurial / subperineurial glia",
  "subperineurial glia" = "Perineurial / subperineurial glia",
  
  # Unannotated
  "unannotated" = "Unannotated",
  "unannotated sws-expressing" = "Unannotated"
)
# bee2fly_major <- c(
#   "Kenyon cells"                      = "Kenyon",
#   "Unannotated"                       = "Unannotated",
#   "Astrocyte-like glia"               = "Glia",
#   "Projection neurons"                = "Cholinergic",
#   "Perineurial / subperineurial glia" = "Glia",
#   "Pm neurons"                        = "Cholinergic",
#   "Cholinergic neurons"               = "Cholinergic",
#   "Optic lobe neurons"                = "OPN",
#   "Photoreceptors"                    = "OPN",
#   "Cortex glia"                       = "Glia",
#   "T neurons"                         = "OPN"
# )



# --- 4.2 映射 ---
anno_vec_bee <- trimws(as.character(meta_bee$annotation))
idx_bee <- match(anno_vec_bee, names(bee_annotation_map))
meta_bee$bee_annotation_major <- unname(bee_annotation_map[idx_bee])

# 未映射的归到 Unannotated
meta_bee$bee_annotation_major[is.na(meta_bee$bee_annotation_major)] <- "Unannotated"

table(meta_bee$bee_annotation_major, useNA = "ifany")

# --- 4.3 精简 meta ---
keep_bee <- c(
  "orig.ident", "nCount_RNA", "nFeature_RNA", "Species","annotation",
  "bee_annotation_major", "group", "colony"
)
meta_bee <- meta_bee[, keep_bee, drop = FALSE]

colnames(meta_bee) <- c(
  "orig.ident", "nCount_RNA", "nFeature_RNA", "Species","bee_annotation",
  "bee_major_annotation", "bee_group", "bee_colony"
)

# --- 4.4 重建蜜蜂对象 ---
count_bee <- LayerData(data_honeybee, assay = "RNA", layer = "counts")
rownames(count_bee) <- as.character(genes_bee)

seudt_bee <- CreateSeuratObject(counts = count_bee,
                                project = "Honeybee",
                                meta.data = meta_bee)

head(seudt_bee@meta.data)
colnames(seudt_bee@meta.data)

# ============================================================
# 5. 果蝇基因名处理
# ============================================================
count_fly <- LayerData(data_fly, assay = "RNA", layer = "counts")

genes_fly <- toupper(rownames(count_fly))
dup_fly <- unique(genes_fly[duplicated(genes_fly)])
genes_fly[genes_fly %in% dup_fly] <- rownames(count_fly)[genes_fly %in% dup_fly]
rownames(count_fly) <- genes_fly

# ============================================================
# 6. 果蝇 meta 精简 + 注释映射 + 重建对象
# ============================================================
meta_fly <- data_fly@meta.data

data_fly$annotation <- sub("_[0-9]+$", "", data_fly@active.ident)
unique(data_fly$annotation)
# [1] "Glu"             "γ-KC"            "Ach"             "αβ-KC"           "GABA"            "CTX"            
# [7] "OPN"             "DOP"             "ENS"             "DOP/SER"         "fru"             "sNPF"           
# [13] "CCHa2"           "Mip"             "Dh31"            "Poxn"            "OCTY"            "Tk"             
# [19] "AST"             "PRN"             "sNPF_CCHa2_AstC" "Clock"           "α'β'-KC"         "Tbh"            
# [25] "NPF_Dh31"        "NPF_AstA"        "SUB"             "RYa"             "SER"             "AstC_FMRFa"     
# [31] "TY"              "Tk_Mip_RYa"      "FMRFa_Dh44"      "MS"              "Tk_sNPF"         "sNPF_Dh44"      
# [37] "FMRFa"  
data_fly@active.ident <- as.factor(data_fly@meta.data[["orig.ident"]])
unique(data_fly@active.ident)
meta_fly <- data_fly@meta.data

# --- 6.2 果蝇注释映射表 ---
fly_annotation_map <- c(
  CTX = "Glia", ENS = "Glia", PRN = "Glia", AST = "Glia", SUB = "Glia",
  
  `γ-KC` = "Kenyon", `αβ-KC` = "Kenyon", `α'β'-KC` = "Kenyon",
  
  DOP = "Monoaminergic", SER = "Monoaminergic", `DOP/SER` = "Monoaminergic",
  OCTY = "Monoaminergic", Tbh = "Monoaminergic", TY = "Monoaminergic",
  
  Clock = "Clock",
  OPN = "OPN",
  Poxn = "Poxn",
  fru = "fru",
  
  sNPF = "Neuropeptidergic",
  CCHa2 = "Neuropeptidergic",
  Mip = "Neuropeptidergic",
  Dh31 = "Neuropeptidergic",
  Tk = "Neuropeptidergic",
  sNPF_CCHa2_AstC = "Neuropeptidergic",
  NPF_Dh31 = "Neuropeptidergic",
  NPF_AstA = "Neuropeptidergic",
  RYa = "Neuropeptidergic",
  AstC_FMRFa = "Neuropeptidergic",
  Tk_Mip_RYa = "Neuropeptidergic",
  FMRFa_Dh44 = "Neuropeptidergic",
  MS = "Neuropeptidergic",
  Tk_sNPF = "Neuropeptidergic",
  sNPF_Dh44 = "Neuropeptidergic",
  FMRFa = "Neuropeptidergic",
  
  Ach = "Cholinergic",
  Glu = "Glutamatergic",
  GABA = "GABAergic"
)

unique(meta_fly$annotation)
meta_fly$Species <- "Drosophila"

# --- 6.3 映射 ---
anno_vec_fly <- trimws(as.character(meta_fly$annotation))
idx_fly <- match(anno_vec_fly, names(fly_annotation_map))
meta_fly$fly_annotation_major <- unname(fly_annotation_map[idx_fly])

meta_fly$fly_annotation_major[is.na(meta_fly$fly_annotation_major)] <- "Unannotated"

table(meta_fly$fly_annotation_major, useNA = "ifany")

# --- 6.4 精简 meta ---
keep_fly <- c(
  "orig.ident", "nCount_RNA", "nFeature_RNA", "Species","annotation",
  "fly_annotation_major")

meta_fly <- meta_fly[, keep_fly, drop = FALSE]

colnames(meta_fly) <- c(
  "orig.ident", "nCount_RNA", "nFeature_RNA", "Species","fly_annotation",
  "fly_major_annotation")

# --- 6.5 重建果蝇对象 ---
seudt_fly <- CreateSeuratObject(counts = count_fly,
                                project = "Drosophila",
                                meta.data = meta_fly)

head(seudt_fly@meta.data)
colnames(seudt_fly@meta.data)

saveRDS(seudt_fly,"seudt_fly.rds")
saveRDS(seudt_bee,"seudt_bee.rds")
# 
