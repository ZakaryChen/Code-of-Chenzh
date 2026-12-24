# Inspect the fly input object and the gene overlap with the dm6 databases
suppressPackageStartupMessages({ library(Seurat) })

## resolve paths relative to this file (works from any working directory)
.script_dir <- local({
  f <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(f) > 0L) dirname(normalizePath(sub("^--file=", "", f[1]))) else getwd()
})
.rdir <- function(...) file.path(.script_dir, ...)
source(.rdir("..", "scenic_functions", "Scenic_anaV_fly.R"))

d <- fly_scenic_defaults()
sce <- readRDS(d$input_rds)
cat("dims:", nrow(sce), "genes x", ncol(sce), "cells\n")
cat("assays:", paste(Assays(sce), collapse = ", "), "\n")
cat("meta cols:", paste(head(colnames(sce@meta.data), 15), collapse = ", "), "\n")
if ("fly_major_annotation" %in% colnames(sce@meta.data)) {
  print(table(sce$fly_major_annotation))
}
g <- rownames(sce)
tfs <- readLines(d$tfs_fname)
db <- readLines(sub("\\.feather$", ".genes.txt", d$database_fnames))
cat("genes:", length(g), "| TF in object:", sum(tfs %in% g),
    "| db genes in object:", sum(db %in% g),
    "| union kept:", length(union(tfs, db[db %in% g])),
    "| union(all db):", length(intersect(union(tfs, db), g)), "\n")
cat("Antp in object:", "Antp" %in% g, "| in db:", "Antp" %in% db, "\n")
cat("CG9570 in object:", "CG9570" %in% g, "| in db:", "CG9570" %in% db, "\n")
cat("sample object genes:", paste(head(g, 10), collapse = ", "), "\n")
cat("sample db genes    :", paste(head(db, 10), collapse = ", "), "\n")
