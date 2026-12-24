# quick pre-flight checks for the test2 pySCENIC scripts
suppressPackageStartupMessages({
## resolve paths relative to this file (works from any working directory)
.script_dir <- local({
  f <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(f) > 0L) dirname(normalizePath(sub("^--file=", "", f[1]))) else getwd()
})
.rdir <- function(...) file.path(.script_dir, ...)

  library(Seurat)
  library(SeuratObject)
})

for (f in c(.rdir("..", "scenic_functions", "Scenic_anaV_fly.R"),
            .rdir("..", "runners", "run_scenic_fly.R"),
            .rdir("..", "plotting", "Scenic_plot_fly.R"))) {
  parse(f)
  cat("parse OK:", f, "\n")
}

# 1. CreateAssayObject(counts=) must provide a `data` layer for heatmap_plot()
m <- matrix(runif(12), nrow = 3,
            dimnames = list(c("A", "B", "C"), paste0("c", 1:4)))
o <- CreateAssayObject(counts = m)
cat("layers:", paste(SeuratObject::Layers(o), collapse = ", "), "\n")
cat("LayerData(data) rows:", nrow(LayerData(o, layer = "data")), "\n")

# 2. feather -> gene list helper
source(.rdir("..", "scenic_functions", "Scenic_anaV_fly.R"))
d <- fly_scenic_defaults()
cat("input_rds exists:", file.exists(d$input_rds), "\n")
cat("bee rds exists  :", file.exists(d$bee_input_rds), "\n")
g <- .ensure_feather_genes(d$database_fnames, d$python_path)
cat("genes txt:", g, "n =", length(readLines(g)), "\n")
tfs <- readLines(d$tfs_fname)
cat("TF list n =", length(tfs), "\n")
cat("TF in db genes:", sum(tfs %in% readLines(g)), "\n")
cat("db paths ok:", all(file.exists(c(d$tfs_fname, d$annotations_fname,
                                     d$database_fnames))), "\n")
