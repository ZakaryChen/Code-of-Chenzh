

final_obj <- readRDS("TrioBrain.integrated_slim_labeled_final.rds")
table(final_obj@active.ident)
DefaultAssay(final_obj) <- "RNA"

##以下通过~/SIBE/data_download/Drosophila_fly/Scripts/Final_cell_id_anno.R （47-57 ）得知代码
Final_idents <- as.character(unique(Idents(final_obj)))
exclude <- c(Final_idents[grep('Unanno', Final_idents)], 0:100)

Anno_idents <- setdiff(Final_idents,exclude)

TrioBrain.integrated_slim_labeled_final_anno_only <- subset(final_obj, idents = Anno_idents)

####
DimPlot(TrioBrain.integrated_slim_labeled_final_anno_only, label=T, reduction='tsne') + NoAxes() + NoLegend()

Dmel_obj <- subset(TrioBrain.integrated_slim_labeled_final_anno_only, subset = grepl("^Dmel_", orig.ident))

table(Dmel_obj@meta.data[["orig.ident"]])

saveRDS(Dmel_obj, file = "Comparative_fly.rds")





