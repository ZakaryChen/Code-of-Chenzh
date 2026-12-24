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
g <- rownames(sce)
tfs <- readLines(d$tfs_fname)
db <- readLines(sub("\\.feather$", ".genes.txt", d$database_fnames))

is_up <- function(x) x == toupper(x) & grepl("[A-Z]", x)
cat("object genes all-upper:", sum(is_up(g)), "/", length(g), "\n")
cat("TF list all-upper:", sum(is_up(tfs)), "/", length(tfs), "\n")
cat("db all-upper:", sum(is_up(db)), "/", length(db), "\n")
cat("head tfs:", paste(head(tfs), collapse = ", "), "\n")
cat("Antp exact in obj:", "Antp" %in% g, "| case-insens:",
    sum(toupper(g) == "ANTP"), "| which:", paste(g[toupper(g) == "ANTP"], collapse = ","), "\n")
cat("TF exact in db:", sum(tfs %in% db), "| case-insens TF in db:",
    sum(toupper(tfs) %in% toupper(db)), "\n")
cat("db genes case-insens matched to object:",
    sum(toupper(db) %in% toupper(g)), "\n")
dup_obj <- sum(duplicated(toupper(g)))
cat("duplicated upper-case object genes:", dup_obj, "\n")
