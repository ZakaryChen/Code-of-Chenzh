# ============================================================================
#                 pySCENIC pipeline  -  Drosophila melanogaster
# ============================================================================
# Adapted from  ~/OL_OPC/pySCENIC/pySCENIC_from_sjx/Scenic_anaV.R
# (function layout, step order, file naming and Seurat integration are kept
#  identical on purpose so that the two projects stay comparable).
#
# Differences with the OL_OPC version:
#   1. species is fixed to fly (dm6 / FlyBase r6.02), no human / mouse branch;
#   2. the cisTarget ranking database is the local feather shipped with the
#      SIBE project (basic_code/resources/cistarget/dm6/flybase_r6.02/mc_v10_clust/
#      gene_based/dm6_v10_clust.genes_vs_motifs.rankings.feather);
#   3. TF list and motif annotations are the FlyBase ones from the same
#      basic_code/resources/ tree;
#   4. the analysis is run ONCE on all cells of the object
#      (no per-cell-type split: no for-loop over cell types).
#
# Usage:
#   source("test2/basic_code/R/scenic_functions/Scenic_anaV_fly.R")
#   sce <- run_scenic_fly(sce, output_dir = "test2/output_fly")
# ============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(data.table)
  library(dplyr)
  library(stringr)
  library(tictoc)
  library(clusterProfiler)
  library(qs)
  library(SeuratDisk)
})

# --- 1. project defaults ----------------------------------------------------

#' Default paths for the SIBE Drosophila pySCENIC run
#'
#' @param root test2 project root; the databases live in basic_code/resources/
#' @return named list with db_base_path, tfs_fname, annotations_fname,
#'   database_fnames, input_rds and pyscenic / python binaries
#' @export
fly_scenic_defaults <- function(root = "/data/home/shimw/SIBE/final_vision/06.Regulon/test2") {
  cis <- file.path(root, "basic_code", "resources", "cistarget")
  rds_dir <- "/data/home/shimw/SIBE/final_vision/02.Integration_and_Cell_Annotation/02.Bee_Cell_Annotation_NEW/results/rds"
  list(
    input_rds         = file.path(rds_dir, "seudt_fly_annotated_v2.rds"),
    bee_input_rds     = file.path(rds_dir, "seudt_bee_annotated_v2.rds"),
    db_base_path      = cis,
    tfs_fname         = file.path(root, "basic_code", "resources",
                                  "allTFs_dmel_676_present_in_reference.txt"),
    annotations_fname = file.path(cis, "motif2tf",
                                  "motifs-v10nr_clust-nr.flybase-m0.001-o0.0.tbl"),
    database_fnames   = file.path(cis, "dm6", "flybase_r6.02", "mc_v10_clust",
                                  "gene_based",
                                  "dm6_v10_clust.genes_vs_motifs.rankings.feather"),
    pyscenic_path     = "/home/wjiang/miniconda3/envs/pyscenic_env/bin/pyscenic",
    python_path       = "/home/wjiang/miniconda3/envs/pyscenic_env/bin/python"
  )
}

# --- 2. helper functions ----------------------------------------------------

#' @title Check that files exist
#' @description Same helper as in Scenic_anaV.R.
#' @param x character vector of file paths.
#' @param stop stop execution when TRUE, otherwise return the missing paths.
#' @return invisible character vector of missing files when stop = FALSE.
#' @keywords internal
.run_check <- function(x, stop = TRUE) {
  not_exist <- x[!file.exists(x)]
  if (length(not_exist) > 0) {
    if (stop) {
      stop(
        paste0(
          "Please check the file path, the file listed below does not exist:\n",
          paste0(not_exist, collapse = "\n")
        )
      )
    } else {
      return(not_exist)
    }
  }
}

#' @title Gene list of a cisTarget ranking database
#' @description The feather file stores motifs x genes ; the gene names are the
#'   column names except the trailing `motifs` index column.  pySCENIC only
#'   needs the gene names, so they are cached next to the feather as
#'   `<database>.genes.txt` (same convention as Scenic_anaV.R).
#' @param feather path of the rankings feather file.
#' @param python_path python interpreter that has pyarrow (pyscenic env).
#' @return path of the `.genes.txt` file.
#' @keywords internal
.ensure_feather_genes <- function(feather, python_path) {
  genes_txt <- sub("\\.feather$", ".genes.txt", feather)
  if (file.exists(genes_txt)) return(genes_txt)

  message("Gene list missing, extracting column names from: ", basename(feather))
  py_code <- c(
    "import sys",
    "import pyarrow.feather as feather",
    "cols = feather.read_table(sys.argv[1], memory_map=True).column_names",
    "cols = [c for c in cols if c != 'motifs']",
    "open(sys.argv[2], 'w').write('\\n'.join(cols) + '\\n')",
    "print(len(cols), 'genes written')"
  )
  py_script <- tempfile(fileext = ".py")
  writeLines(py_code, py_script)
  status <- system2(python_path, c(py_script, shQuote(feather), shQuote(genes_txt)))
  unlink(py_script)
  if (status != 0L || !file.exists(genes_txt)) {
    stop("Failed to build gene list from the feather database: ", feather)
  }
  genes_txt
}

#' @title Resolve the fly SCENIC database paths
#' @description Fly counterpart of `.get_scenic_db_paths()` in Scenic_anaV.R.
#' @param db_base_path cistarget resources folder.
#' @param tfs_fname TF list file.
#' @param annotations_fname motif -> TF annotation table.
#' @param database_fnames ranking feather file(s).
#' @return list with the same field names as Scenic_anaV.R plus `genes_txt`.
#' @keywords internal
.get_scenic_db_paths_fly <- function(db_base_path,
                                     tfs_fname,
                                     annotations_fname,
                                     database_fnames) {
  message("Configuring paths for Drosophila melanogaster (dm6 / FlyBase r6.02).")
  list(
    tfs_fname         = tfs_fname,
    annotations_fname = annotations_fname,
    database_fnames   = database_fnames
  )
}

#' @title Keep only genes present in the SCENIC databases
#' @description Fly counterpart of `.filter_genes_for_scenic()`.
#'
#' The SIBE fly object stores gene symbols in UPPER CASE (`ANTP`, `VPS11`)
#' while the dm6 cisTarget ranking database uses canonical FlyBase symbols
#' (`Antp`, `Vps11`).  pySCENIC matches the loom column names against the
#' feather column names **exactly**, so the genes have to be matched
#' case-insensitively here and then renamed to the canonical database symbol.
#' Without this step only 4,363 of the 9,549 genes would survive the intersect
#' (a pure case mismatch, not a biological difference).
#'
#' @param seurat_obj input Seurat object.
#' @param db_paths output of `.get_scenic_db_paths_fly()` + `genes_txt`.
#' @return list(seurat = filtered + renamed object,
#'              tf_file = canonical TF list written to disk,
#'              n_genes = number of retained genes)
#' @keywords internal
.filter_genes_for_scenic_fly <- function(seurat_obj, db_paths) {
  log_info <- function(...) message(paste0(Sys.time(), " ", ...))
  log_info("Filtering genes based on the SCENIC databases...")

  tfs <- fread(db_paths$tfs_fname, header = FALSE)$V1
  db_genes <- fread(db_paths$genes_txt, header = FALSE)$V1

  # canonical database symbol for every UPPER-CASE key
  canon <- db_genes[!duplicated(toupper(db_genes))]
  names(canon) <- toupper(canon)

  genes_in_seurat <- rownames(seurat_obj)
  key <- toupper(genes_in_seurat)
  keep <- key %in% names(canon)
  new_names <- unname(canon[key[keep]])

  n_initial <- length(genes_in_seurat)
  n_final <- sum(keep)
  log_info(paste("Initial number of genes in Seurat object:", n_initial))
  log_info(paste("Number of genes in the cisTarget database:", length(db_genes)))
  log_info(paste("Number of genes kept for analysis:", n_final,
                 paste0("(", round(n_final / n_initial * 100, 2), "%)",
                        " [case-insensitive match, renamed to FlyBase symbols]")))
  log_info(paste("TFs in the fly list:", length(tfs),
                 "| TFs found in the database:", sum(toupper(tfs) %in% names(canon))))

  if (n_final < 1000) {
    warning("Fewer than 1000 genes remaining after filtering. This may be too few for a robust GRN analysis.")
  }

  # --- rename to canonical symbols (pyscenic needs exact feather column names)
  # SeuratObject does not export a stable RenameFeatures() in every version, so
  # the filtered counts matrix is rebuilt with the canonical feature names.
  counts <- SeuratObject::LayerData(seurat_obj, assay = "RNA", layer = "counts")
  counts <- counts[genes_in_seurat[keep], , drop = FALSE]
  rownames(counts) <- new_names
  sub_obj <- CreateSeuratObject(counts = counts, meta.data = seurat_obj@meta.data)
  sub_obj <- Seurat::SetAssayData(sub_obj, assay = "RNA", layer = "data",
                                  new.data = counts)

  # --- canonical TF list: only TFs that exist in the ranking database
  tf_canon <- unname(canon[toupper(tfs)])
  tf_canon <- tf_canon[!is.na(tf_canon) & tf_canon %in% new_names]
  tf_file <- file.path(tempdir(), "tf_list_canonical.txt")
  writeLines(unique(tf_canon), tf_file)
  log_info(paste("TFs kept for GRNBoost2:", length(unique(tf_canon))))

  list(seurat = sub_obj, tf_file = tf_file, n_genes = n_final)
}

# --- 3. main function -------------------------------------------------------

#' @title Run the pySCENIC pipeline on the whole Drosophila dataset
#' @description Single-pass (all cells together, no per-cell-type loop) version
#'   of `run_scenic_V()` from Scenic_anaV.R, configured for dm6 / FlyBase r6.02.
#'
#' Steps are identical to Scenic_anaV.R:
#'   0. write the counts matrix as a loom file (SeuratDisk::as.loom);
#'   1. `pyscenic grn`   -> adjacencies (GRNBoost2);
#'   2. `pyscenic ctx`   -> regulons (cisTarget motif pruning);
#'   3. `pyscenic aucell`-> AUC matrix;
#'   4. build the TF-target table from the GMT;
#'   5. add a `scenic` assay (AUC values) to the original object.
#'
#' @param seurat_obj Seurat object with a RNA assay / counts layer.
#' @param output_dir directory for all intermediate and result files.
#' @param db_paths optional list from `.get_scenic_db_paths_fly()`; defaults to
#'   the SIBE dm6 resources.
#' @param pyscenic_path full path of the pyscenic executable.
#' @param python_path python of the same environment (used to read the feather).
#' @param ncores number of workers (default 64).
#' @param seed GRNBoost2 seed (default 717).
#' @param force rerun all steps even if the intermediate files exist.
#' @param genes_filtered set to TRUE when the object is already filtered.
#' @return list(seurat = object with `scenic` assay, files = named paths).
#' @export
run_scenic_fly <- function(seurat_obj,
                           output_dir,
                           db_paths = NULL,
                           pyscenic_path = NULL,
                           python_path = NULL,
                           ncores = 64,
                           seed = 717,
                           force = FALSE,
                           genes_filtered = FALSE) {

  log_info <- function(...) message(paste0(Sys.time(), " ", ...))
  log_info("--- Starting pySCENIC pipeline (Drosophila, whole dataset) ---")

  defaults <- fly_scenic_defaults()
  if (is.null(db_paths)) {
    db_paths <- .get_scenic_db_paths_fly(
      db_base_path      = defaults$db_base_path,
      tfs_fname         = defaults$tfs_fname,
      annotations_fname = defaults$annotations_fname,
      database_fnames   = defaults$database_fnames
    )
  }
  if (is.null(pyscenic_path)) pyscenic_path <- defaults$pyscenic_path
  if (is.null(python_path))   python_path   <- defaults$python_path

  .run_check(pyscenic_path)
  .run_check(python_path)
  .run_check(c(db_paths$tfs_fname, db_paths$annotations_fname,
               db_paths$database_fnames))
  db_paths$genes_txt <- .ensure_feather_genes(db_paths$database_fnames[1],
                                              python_path)
  log_info("All database files are present.")

  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  original_seurat_obj <- seurat_obj

  tf_fname <- db_paths$tfs_fname
  if (!genes_filtered) {
    filtered <- .filter_genes_for_scenic_fly(seurat_obj, db_paths)
    seurat_obj <- filtered$seurat
    tf_fname   <- file.path(output_dir, "tf_list_canonical.txt")
    file.copy(filtered$tf_file, tf_fname, overwrite = TRUE)
  }

  # --- intermediate file names (same schema as Scenic_anaV.R) ---
  expression_loom_fname <- file.path(output_dir, "expression_mtx.loom")
  module_fname          <- file.path(output_dir, "expression_mtx.adjacencies.tsv")
  signatures_fname      <- file.path(output_dir, "regulons.gmt")
  auc_mtx_fname         <- file.path(output_dir, "auc_mtx.csv")
  tfs_target_fname      <- file.path(output_dir, "tfs_target.tsv")

  if (force) {
    unlink(c(expression_loom_fname, module_fname, signatures_fname,
             auc_mtx_fname, tfs_target_fname))
  }

  # --- step 0 : loom ---
  if (!file.exists(expression_loom_fname)) {
    log_info("Step 0: writing the expression matrix as a loom file...")
    tic("Write expression matrix (loom)")
    if (inherits(seurat_obj[["RNA"]], "Assay5")) {
      rna_layers <- SeuratObject::Layers(seurat_obj[["RNA"]])
      if (length(rna_layers) > 1) {
        log_info(paste("RNA assay has multiple layers:", paste(rna_layers, collapse = ", ")))
        seurat_obj <- SeuratObject::JoinLayers(seurat_obj, assay = "RNA")
      }
    }
    loom <- SeuratDisk::as.loom(x = seurat_obj, filename = expression_loom_fname,
                                assay = "RNA", layer = "counts")
    loom$close_all()
    toc()
  } else {
    log_info("Step 0: loom file already exists, skipping.")
  }

  # --- step 1 : GRNBoost2 ---
  if (!file.exists(module_fname)) {
    log_info("Step 1 (GRN): inferring co-expression modules on all cells...")
    tic("Run grn")
    status <- system2(
      command = pyscenic_path,
      args = c("grn", "--num_workers", ncores, "--seed", seed,
               "--output", shQuote(module_fname),
               shQuote(expression_loom_fname), shQuote(tf_fname))
    )
    toc()
    if (status != 0L) stop("pyscenic grn failed with status ", status)
  } else {
    log_info("Step 1 (GRN): output exists, skipping.")
  }

  # --- step 2 : cisTarget ---
  if (!file.exists(signatures_fname)) {
    log_info("Step 2 (CTX): motif enrichment and target pruning...")
    tic("Run ctx")
    status <- system2(
      command = pyscenic_path,
      args = c("ctx", shQuote(module_fname), shQuote(db_paths$database_fnames),
               "--annotations_fname", shQuote(db_paths$annotations_fname),
               "--expression_mtx_fname", shQuote(expression_loom_fname),
               "--mode", "custom_multiprocessing",
               "--num_workers", ncores,
               "--output", shQuote(signatures_fname))
    )
    toc()
    if (status != 0L) stop("pyscenic ctx failed with status ", status)
  } else {
    log_info("Step 2 (CTX): output exists, skipping.")
  }

  # --- step 3 : AUCell ---
  if (!file.exists(auc_mtx_fname)) {
    log_info("Step 3 (AUCell): quantifying regulon activity...")
    tic("Run aucell")
    status <- system2(
      command = pyscenic_path,
      args = c("aucell", shQuote(expression_loom_fname), shQuote(signatures_fname),
               "--output", shQuote(auc_mtx_fname), "--num_workers", ncores)
    )
    toc()
    if (status != 0L) stop("pyscenic aucell failed with status ", status)
  } else {
    log_info("Step 3 (AUCell): output exists, skipping.")
  }

  # --- step 4 : TF-target table ---
  if (!file.exists(tfs_target_fname)) {
    log_info("Step 4: building the TF-target table...")
    signatures <- clusterProfiler::read.gmt(signatures_fname)
    signatures_count <- signatures |> dplyr::count(term)
    signatures <- left_join(signatures, signatures_count, by = "term") |>
      mutate(term = str_split_fixed(string = term, pattern = "\\(", n = 2)[, 1]) |>
      mutate(symbol = paste0(term, " (", n, "g)")) |>
      dplyr::select(symbol, tf = term, target_gene = gene)
    write.csv(signatures, tfs_target_fname, row.names = FALSE)
  } else {
    log_info("Step 4: TF-target table exists, skipping.")
  }

  # --- step 5 : add the scenic assay ---
  log_info("Step 5: adding the SCENIC assay to the Seurat object...")
  auc_mtx_orig <- read.csv(auc_mtx_fname, row.names = 1, check.names = FALSE)
  auc_mtx <- t(auc_mtx_orig)
  ## keep FlyBase suffixes such as E(bx); only drop the trailing "(+),"
  rownames(auc_mtx) <- sub("\\(\\+\\),?$", "", rownames(auc_mtx))

  common_cells <- intersect(colnames(original_seurat_obj), colnames(auc_mtx))
  if (length(common_cells) == 0) {
    message("Seurat object cell names (first 5):")
    print(head(colnames(original_seurat_obj), 5))
    message("SCENIC AUC matrix cell names (first 5):")
    print(head(colnames(auc_mtx), 5))
    stop("No common cells between the Seurat object and the SCENIC AUC matrix.")
  }
  log_info(paste("Found", length(common_cells), "common cells."))

  auc_mtx_filtered <- auc_mtx[, colnames(original_seurat_obj), drop = FALSE]
  original_seurat_obj[["scenic"]] <- CreateAssayObject(counts = auc_mtx_filtered)

  log_info("--- pySCENIC pipeline finished successfully ---")
  log_info(paste("All intermediate files are located in:", output_dir))
  attr(original_seurat_obj, "scenic_files") <- c(
    loom        = expression_loom_fname,
    adjacencies = module_fname,
    regulons    = signatures_fname,
    auc         = auc_mtx_fname,
    tfs_target  = tfs_target_fname
  )
  original_seurat_obj
}
