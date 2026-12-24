
setwd("~/SIBE/data_download/Apis_mellifera_honeybee")

list.files()

system("tar -tf GSE142044_files.tar | head -30")

system("tar -xf GSE142044_files.tar")

list.files()

system("tar -tzf GSM4218160_ForagersO2.tar.gz | head -20")

library(dplyr)
library(Seurat)

files <- list.files(pattern = "^GSM.*\\.tar\\.gz$")

objs <- lapply(files, function(f) {
  
  id <- sub("\\.tar\\.gz$", "", f)
  
  # 获取压缩包内部的实际样本目录名
  folder <- system(
    sprintf("tar -tzf %s | head -1", shQuote(f)),
    intern = TRUE
  )
  folder <- sub("/$", "", folder)
  
  # 解压
  if (!dir.exists(folder)) {
    system(sprintf("tar -xzf %s", shQuote(f)))
  }
  
  # 读取10X
  counts <- Read10X(
    data.dir = file.path(folder, "filtered_feature_bc_matrix")
  )
  
  CreateSeuratObject(
    counts = counts,
    project = id,
    min.cells = 0,
    min.features = 0
  )
})

names(objs) <- sub("\\.tar\\.gz$", "", files)

# 合并
sce <- merge(
  objs[[1]],
  y = objs[-1],
  add.cell.ids = names(objs)
)

sce
saveRDS(sce,"~/SIBE/data_download/Apis_mellifera_honeybee/origin.rds")

setwd("~/SIBE/data_download/Apis_mellifera_honeybee/otherfiles")
list.files()

untar("Tranielloetal_figshare.tar.gz")

obj <- readRDS("sf.combined_forBiocluster.rds")
obj <- UpdateSeuratObject(obj)

# > slotNames(obj)
# [1] "assays"       "meta.data"    "active.assay" "active.ident" "graphs"      
# [6] "neighbors"    "reductions"   "images"       "project.name" "misc"        
# [11] "version"      "commands"     "tools"       
# > names(obj@assays)
# [1] "RNA"        "integrated"
# > names(obj@reductions)
# [1] "pca"  "umap"
# > table(obj$group)
# 
# forager soldier 
# 13440   10285 
# > table(obj$ColAggression)
# 
# HIGH   LOW 
# 12259 11466 
# > table(obj$colony)
# 
# O2  O22  O38  O43 
# 5856 6252 6007 5610 
# > table(obj$group, obj$colony)
# 
# O2  O22  O38  O43
# forager 3609 3829 2900 3102
# soldier 2247 2423 3107 2508


## 根据作者提供的文件"~/SIBE/data_download/Apis_mellifera_honeybee/otherfiles/upload to figshare/Single-Cell RNA-Seq DEGs and GRNs - Code and Data"
## 建立 cluster -> cell type 对应关系
celltype_map <- c(
  "0"  = "non-compact Kenyon cells",
  "1"  = "unannotated",
  "2"  = "astrocyte-like glia",
  "3"  = "unannotated",
  "4"  = "inner-compact Kenyon cells",
  "5"  = "unannotated",
  "6"  = "cholinergic neurons",
  "7"  = "adPNs",
  "8"  = "unannotated",
  "9"  = "subperineurial glia",
  "10" = "inner-compact Kenyon cells",
  "11" = "unannotated optic lobe",
  "12" = "adPNs",
  "13" = "perineurial glia",
  "14" = "Pm1/Pm2/Pm3 neurons",
  "15" = "adPNs",
  "16" = "non-compact Kenyon cells",
  "17" = "non-compact Kenyon cells",
  "18" = "astrocyte-like glia",
  "19" = "retinal cells",
  "20" = "Kenyon cells",
  "21" = "non-compact Kenyon cells",
  "22" = "Kenyon cells",
  "23" = "inner-compact Kenyon cells",
  "24" = "unannotated optic lobe",
  "25" = "C2/C3 neurons",
  "26" = "unannotated optic lobe",
  "27" = "cortex glia",
  "28" = "unannotated optic lobe",
  "29" = "lPNs",
  "30" = "unannotated optic lobe",
  "31" = "Kenyon cells",
  "32" = "T1 neurons",
  "33" = "unannotated optic lobe",
  "34" = "Pm1/Pm2/Pm3 neurons",
  "35" = "Pm1/Pm2/Pm3 neurons",
  "36" = "unannotated sws-expressing",
  "37" = "unannotated optic lobe",
  "38" = "Kenyon cells",
  "39" = "lPNs",
  "40" = "T1 neurons",
  "41" = "T4/T5 neurons",
  "42" = "adPNs",
  "43" = "unannotated optic lobe",
  "44" = "Mi1 neurons",
  "45" = "unannotated",
  "46" = "astrocyte-like glia",
  "47" = "unannotated"
)

# 添加 annotation
obj$annotation <- unname(celltype_map[as.character(obj$seurat_clusters)])

# 检查
table(obj$annotation)

DimPlot(
  obj,
  group.by = "annotation",
  label = TRUE,
  repel = TRUE,
  pt.size = 0.3
) +
  NoAxes()

obj$celltype_major <- case_when(
  obj$annotation %in% c(
    "astrocyte-like glia",
    "cortex glia",
    "perineurial glia",
    "subperineurial glia",
    "unannotated sws-expressing"
  ) ~ "Glia",
  
  obj$annotation %in% c(
    "retinal cells"
  ) ~ "Retinal cells",
  
  obj$annotation %in% c(
    "unannotated optic lobe"
  ) ~ "Optic lobe",
  
  obj$annotation %in% c(
    "unannotated"
  ) ~ "Unannotated",
  
  TRUE ~ "Neurons"
)

table(obj$celltype_major)
DimPlot(obj, group.by = "celltype_major", label = TRUE)

DefaultAssay(obj) <- "RNA" 

saveRDS(obj,"~/SIBE/data_download/Apis_mellifera_honeybee/Apis_mellifera_honeybee.rds")


