#!/usr/bin/env Rscript
# ============================================================================
#  pySCENIC : honeybee (Apis mellifera) counterpart of Scenic_anaV.R
# ============================================================================
#  The reference script (and test2/basic_code/R/scenic_functions/Scenic_anaV_fly.R) run pySCENIC in the
#  namespace of the species' own annotation.  For the honeybee object that is
#  not possible: the only cisTarget ranking available in 06.Regulon is the
#  Drosophila dm6 v10 feather, and pySCENIC matches loom column names against
#  the ranking columns character for character.
#
#  The bee object is therefore translated into the dm6 namespace *before* the
#  pipeline starts, using the one-to-one orthologue table that 06.Regulon
#  already ships (basic_code/resources/bee/bee_gene_ortholog_map.tsv):
#
#     bee gene (LOC鈥?symbol)  --one-to-one orthologue-->  FLY SYMBOL
#
#  Everything downstream (loom -> GRNBoost2 -> cisTarget dm6 -> AUCell ->
#  Seurat `scenic` assay) is then exactly the same code as the fly run, which
#  is also what makes the two runs directly comparable.  Regulon and target
#  names are consequently reported in FlyBase symbols, as in 06.Regulon.
#
#  Differences from the fly run, in one line: the object is remapped and
#  deduplicated before step 0, so only genes with a one-to-one orthologue enter
#  the GRN (5.7k of 11.1k bee genes).
# ============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(Matrix)
  library(data.table)
})

# --- make the fly machinery available (shared steps 0-5) --------------------
.local_source_fly <- function() {
  script_file <- sub("^--file=", "",
                     grep("^--file=", commandArgs(FALSE), value = TRUE))
  this_dir <- if (length(script_file) > 0L) {
    dirname(normalizePath(script_file[1]))
  } else {
    getwd()
  }
  if (!exists("run_scenic_fly", mode = "function")) {
    cand <- c(file.path(this_dir, "Scenic_anaV_fly.R"),
              file.path(Sys.getenv("TEST2_ROOT",
                                  "/data/home/shimw/SIBE/final_vision/06.Regulon/test2"),
                        "basic_code/R/scenic_functions/Scenic_anaV_fly.R"))
    hit <- cand[file.exists(cand)]
    if (length(hit) == 0L) stop("cannot locate Scenic_anaV_fly.R; set TEST2_ROOT")
    source(hit[1])
  }
  invisible(this_dir)
}

#' @title Default paths for the honeybee pySCENIC run
#' @param root test2 root directory; the orthologue tables live in basic_code/resources/bee/.
#' @return list of paths.
#' @export
bee_scenic_defaults <- function(root = "/data/home/shimw/SIBE/final_vision/06.Regulon/test2") {
  input_dir <- file.path(
    "/data/home/shimw/SIBE/final_vision/02.Integration_and_Cell_Annotation",
    "02.Bee_Cell_Annotation_NEW/results/rds"
  )
  list(
    root        = root,
    input_rds   = file.path(input_dir, "seudt_bee_nonoptic_main_v2.rds"),
    ortho_map   = file.path(root, "basic_code/resources/bee/bee_gene_ortholog_map.tsv"),
    ortho_1to1  = file.path(root, "basic_code/resources/bee/bee_1to1_orthologs.tsv"),
    major_field = "bee_major_annotation",
    fine_field  = "bee_annotation",
    # The non-optic main-comparison object groups cells by comparison_group
    # (Glia, Kenyon, OPN, Cholinergic, Monoaminergic, fru, GABAergic).  That
    # column also labels cells whose fine annotation is `Unannotated`, so the
    # Unannotated filter must be off for this object (15,899 cells kept).
    group_by         = "comparison_group",
    drop_unannotated = FALSE
  )
}

#' @title Load the bee object the way 01_prepare.R does
#' @description Join layers and, optionally, drop `Unannotated` cells.
#' @param path rds path.
#' @param major_field metadata column with the major annotation.
#' @param drop_unannotated drop cells whose `major_field` value is Unannotated.
#' @return Seurat object (RNA assay, counts + data layers).
#' @export
load_bee_object <- function(path = bee_scenic_defaults()$input_rds,
                            major_field = bee_scenic_defaults()$major_field,
                            drop_unannotated = TRUE) {
  obj <- readRDS(path)
  DefaultAssay(obj) <- "RNA"
  if (inherits(obj[["RNA"]], "Assay5") && length(Layers(obj[["RNA"]])) > 1L) {
    obj <- JoinLayers(obj, assay = "RNA")
  }
  if (!major_field %in% colnames(obj@meta.data)) {
    stop("Metadata column not found: ", major_field)
  }
  if (drop_unannotated) {
    lab <- trimws(as.character(obj@meta.data[[major_field]]))
    keep <- !is.na(lab) & nzchar(lab) & !tolower(lab) %in% "unannotated"
    message("Cells: ", ncol(obj), " -> ", sum(keep),
            " after dropping Unannotated (", sum(!keep), " removed)")
    obj <- subset(obj, cells = colnames(obj)[keep])
  } else {
    message("Cells: ", ncol(obj), " kept (Unannotated not dropped)")
  }
  obj <- NormalizeData(obj, assay = "RNA", normalization.method = "LogNormalize",
                       scale.factor = 1e4, verbose = FALSE)
  obj
}

#' @title Rename bee genes to their Drosophila one-to-one orthologues
#' @description Keeps `bee_gene` rows flagged `mapped_to_fly` / `usable_for_ctx`,
#'   collapses several bee genes mapping to the same fly symbol by keeping the
#'   one with the highest total UMI count, and renames the feature names to the
#'   upper-case fly symbol (the fly object uses upper-case names too).
#' @param seurat_obj bee Seurat object (counts + data).
#' @param ortho_map orthologue table (default `bee_scenic_defaults()$ortho_map`).
#' @return list(seurat = remapped object, map = used mapping table,
#'   stats = named vector of counts).
#' @export
map_bee_genes_to_fly <- function(seurat_obj,
                                 ortho_map = bee_scenic_defaults()$ortho_map) {
  if (!file.exists(ortho_map)) stop("Orthologue table not found: ", ortho_map)
  map <- fread(ortho_map, stringsAsFactors = FALSE)
  required <- c("bee_gene", "fly_gene_name_upper")
  missing <- setdiff(required, colnames(map))
  if (length(missing) > 0L) {
    stop("Orthologue table lacks: ", paste(missing, collapse = ", "))
  }
  n_raw <- nrow(map)

  # The bee object is not stored under NCBI LOC ids alone: 06.Regulon's bee
  # annotation already renamed every annotated feature to its upper-case
  # Drosophila orthologue symbol (URM1, AGPS, SCCRO4), and only genes without
  # an orthologue keep a LOC id (LOC551555).  The orthologue table keeps the
  # bee side (LOC id in `bee_gene`) next to the fly symbol, so the join runs
  # the other way round: object feature -> fly symbol.
  #   1. object name == fly_gene_name_upper  (already renamed, the common case)
  #   2. object name == bee_gene             (LOC id kept in the object)
  genes <- rownames(seurat_obj)
  cand <- copy(map)
  if ("mapped_to_fly" %in% colnames(cand)) {
    cand <- cand[cand$mapped_to_fly %in% TRUE]
  }
  if ("usable_for_ctx" %in% colnames(cand)) {
    cand <- cand[cand$usable_for_ctx %in% TRUE]
  }
  cand$fly_symbol <- toupper(trimws(as.character(cand$fly_gene_name_upper)))
  cand <- cand[!is.na(cand$fly_symbol) & nzchar(cand$fly_symbol)]
  if (nrow(cand) == 0L) stop("Orthologue table has no usable mapped row")

  m_sym <- match(toupper(trimws(genes)), cand$fly_symbol)
  m_loc <- match(trimws(genes), trimws(as.character(cand$bee_gene)))
  idx <- ifelse(!is.na(m_sym), m_sym, m_loc)
  sel <- !is.na(idx)
  message("Orthologue table: ", sum(sel), " of ", length(genes),
          " object features resolve to a fly symbol (",
          sum(!is.na(m_sym)), " already renamed, ",
          sum(is.na(m_sym) & !is.na(m_loc)), " via LOC id)")

  map <- data.table(
    bee_key = genes[sel],
    fly_gene_name_upper = cand$fly_symbol[idx[sel]]
  )
  if (nrow(map) == 0L) stop("No bee gene in the object matches the orthologue table")

  counts <- SeuratObject::LayerData(seurat_obj, assay = "RNA", layer = "counts")
  data   <- SeuratObject::LayerData(seurat_obj, assay = "RNA", layer = "data")
  totals <- Matrix::rowSums(counts)
  map$bee_total_counts <- as.numeric(totals[map$bee_key])

  # several bee genes -> one fly symbol : keep the most expressed bee gene
  map <- map[order(-map$bee_total_counts), ]
  n_before <- nrow(map)
  map <- map[!duplicated(map$fly_gene_name_upper)]
  n_dup <- n_before - nrow(map)

  bee_genes <- map$bee_key
  fly_names <- map$fly_gene_name_upper

  counts_sub <- counts[bee_genes, , drop = FALSE]
  rownames(counts_sub) <- fly_names
  data_sub <- data[bee_genes, , drop = FALSE]
  rownames(data_sub) <- fly_names

  sub_obj <- CreateSeuratObject(counts = counts_sub, meta.data = seurat_obj@meta.data)
  sub_obj <- SetAssayData(sub_obj, assay = "RNA", layer = "data", new.data = data_sub)

  stats <- c(
    orthologue_rows            = n_raw,
    orthologue_rows_usable     = n_before,
    fly_symbols_kept           = length(fly_names),
    bee_genes_collapsed_drops  = n_dup,
    bee_genes_total            = length(genes),
    pct_bee_genes_used         = round(100 * length(fly_names) / length(genes), 2)
  )
  message("Orthologue mapping: ", length(fly_names), " fly symbols from ",
          length(genes), " bee genes (", stats[["pct_bee_genes_used"]], "%), ",
          n_dup, " genes dropped as duplicate fly symbols")

  list(seurat = sub_obj, map = as.data.frame(map), stats = stats)
}

#' @title Write the loom/tf-list inputs for the fork-pool GRN step
#' @description `pyscenic grn` cannot reach its Dask workers on this host (see
#'   README), so the bee run is prepared in two phases: this function writes
#'   `expression_mtx.loom` + `tf_list_canonical.txt`, `run_grn_pool_bee.sh`
#'   builds the adjacency table, then `run_scenic_bee.R` resumes at cisTarget.
#' @return list(seurat = filtered object, files = paths written).
#' @export
prep_scenic_bee <- function(seurat_obj, output_dir,
                            db_paths = NULL, python_path = NULL) {
  invisible(.local_source_fly())
  defaults <- fly_scenic_defaults()
  if (is.null(db_paths)) {
    db_paths <- .get_scenic_db_paths_fly(
      db_base_path      = defaults$db_base_path,
      tfs_fname         = defaults$tfs_fname,
      annotations_fname = defaults$annotations_fname,
      database_fnames   = defaults$database_fnames
    )
  }
  if (is.null(python_path)) python_path <- defaults$python_path
  db_paths$genes_txt <- .ensure_feather_genes(db_paths$database_fnames[1], python_path)

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  mapped <- map_bee_genes_to_fly(seurat_obj)
  write.table(mapped$map,
              file = file.path(output_dir, "bee_to_fly_gene_map_used.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(data.frame(stat = names(mapped$stats), value = as.numeric(mapped$stats)),
              file = file.path(output_dir, "bee_ortholog_mapping_stats.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)

  filtered <- .filter_genes_for_scenic_fly(mapped$seurat, db_paths)
  tf_fname <- file.path(output_dir, "tf_list_canonical.txt")
  file.copy(filtered$tf_file, tf_fname, overwrite = TRUE)

  loom_fname <- file.path(output_dir, "expression_mtx.loom")
  if (!file.exists(loom_fname)) {
    obj <- filtered$seurat
    if (inherits(obj[["RNA"]], "Assay5") && length(Layers(obj[["RNA"]])) > 1L) {
      obj <- JoinLayers(obj, assay = "RNA")
    }
    loom <- SeuratDisk::as.loom(x = obj, filename = loom_fname,
                                assay = "RNA", layer = "counts")
    loom$close_all()
  }
  message("Prepared: ", loom_fname, " and ", tf_fname)
  list(seurat = filtered$seurat,
       files = c(loom = loom_fname, tf_list = tf_fname))
}

#' @title Run pySCENIC on the honeybee dataset (all cells, dm6 namespace)
#' @description Maps the bee object into FlyBase symbols and delegates to
#'   `run_scenic_fly()`, i.e. steps 0-5 of Scenic_anaV.R unchanged.
#' @return list(seurat = object with `scenic` assay, files = intermediates).
#' @export
run_scenic_bee <- function(seurat_obj, output_dir,
                           db_paths = NULL, pyscenic_path = NULL,
                           python_path = NULL, ncores = 64, seed = 717,
                           force = FALSE) {
  invisible(.local_source_fly())
  mapped <- map_bee_genes_to_fly(seurat_obj)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  write.table(mapped$map,
              file = file.path(output_dir, "bee_to_fly_gene_map_used.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(data.frame(stat = names(mapped$stats), value = as.numeric(mapped$stats)),
              file = file.path(output_dir, "bee_ortholog_mapping_stats.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
  run_scenic_fly(mapped$seurat, output_dir = output_dir, db_paths = db_paths,
                 pyscenic_path = pyscenic_path, python_path = python_path,
                 ncores = ncores, seed = seed, force = force)
}
