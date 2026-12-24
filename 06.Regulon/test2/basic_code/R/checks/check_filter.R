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

db <- .get_scenic_db_paths_fly(d$db_base_path, d$tfs_fname,
                               d$annotations_fname, d$database_fnames)
db$genes_txt <- .ensure_feather_genes(d$database_fnames, d$python_path)

flt <- .filter_genes_for_scenic_fly(sce, db)
cat("kept genes:", flt$n_genes, "\n")
cat("renamed example:", paste(head(rownames(flt$seurat), 8), collapse = ", "), "\n")
cat("TF file lines:", length(readLines(flt$tf_file)), "\n")
cat("TF file head:", paste(head(readLines(flt$tf_file), 5), collapse = ", "), "\n")
cat("cells:", ncol(flt$seurat), "\n")

# loom smoke test on the filtered object
tmp <- tempfile(fileext = ".loom")
suppressPackageStartupMessages(library(SeuratDisk))
loom <- SeuratDisk::as.loom(flt$seurat, filename = tmp, assay = "RNA", layer = "counts")
loom$close_all()
cat("loom written:", file.exists(tmp), "\n")
unlink(tmp)
