# =============================================================================
# CrossMet-PMN: External Data Adapter
# =============================================================================
# Version:  1.0.0
# Purpose:
#   Convert external validation datasets into the standard Layer 1 interface:
#     deg/deg_input.csv
#     bulk/expr_symbol.rds
#     bulk/metadata.rds
#     xcell/xcell_scores.rds
#     scrna/source_seurat.rds
#     tcga/model_df_*.rds
#
# This adapter standardizes common processed inputs. It does not replace
# dataset-specific QC, normalization, batch correction, or biological curation.
# =============================================================================

# ---- Path helpers ------------------------------------------------------------

.ADAPTER_SCRIPT_DIR <- tryCatch(
  dirname(normalizePath(sys.frame(1)$ofile)),
  error = function(e) getwd()
)

.mkdir <- function(path) {
  dir.create(path, showWarnings = FALSE, recursive = TRUE)
  normalizePath(path, mustWork = FALSE)
}

.norm_path <- function(path) {
  if (is.null(path) || length(path) == 0 || is.na(path[1]) || !nzchar(path[1])) {
    return(NULL)
  }
  normalizePath(path[1], mustWork = FALSE)
}

.read_any_table <- function(path, check_names = FALSE) {
  path <- .norm_path(path)
  if (is.null(path) || !file.exists(path)) stop("[ERROR] File not found: ", path)

  ext <- tolower(tools::file_ext(path))
  if (ext == "rds") return(readRDS(path))
  if (ext == "csv") {
    return(utils::read.csv(path, check.names = check_names, stringsAsFactors = FALSE))
  }
  if (ext %in% c("tsv", "txt")) {
    return(utils::read.delim(path, check.names = check_names, stringsAsFactors = FALSE))
  }
  stop("[ERROR] Unsupported file extension: ", ext, " for ", path)
}

.find_col <- function(df, candidates, required = TRUE, label = "column") {
  hit <- candidates[candidates %in% colnames(df)]
  if (length(hit) > 0) return(hit[1])

  norm <- function(x) tolower(gsub("[^A-Za-z0-9]", "", x))
  idx <- match(norm(candidates), norm(colnames(df)))
  idx <- idx[!is.na(idx)]
  if (length(idx) > 0) return(colnames(df)[idx[1]])

  if (required) {
    stop(sprintf(
      "[ERROR] Could not find %s. Tried: %s. Available: %s",
      label, paste(candidates, collapse = ", "), paste(colnames(df), collapse = ", ")
    ))
  }
  NULL
}

.clean_gene_symbols <- function(x) {
  x <- trimws(as.character(x))
  toupper(x)
}

.collapse_gene_matrix <- function(mat, method = c("max_mean", "mean", "first")) {
  method <- match.arg(method)
  genes <- rownames(mat)
  if (!any(duplicated(genes))) return(mat)

  split_idx <- split(seq_along(genes), genes)
  collapsed <- lapply(split_idx, function(idx) {
    sub <- mat[idx, , drop = FALSE]
    if (length(idx) == 1) return(as.numeric(sub[1, ]))
    if (method == "first") return(as.numeric(sub[1, ]))
    if (method == "mean") return(colMeans(sub, na.rm = TRUE))
    score <- rowMeans(sub, na.rm = TRUE)
    as.numeric(sub[which.max(score), ])
  })
  out <- do.call(rbind, collapsed)
  rownames(out) <- names(split_idx)
  colnames(out) <- colnames(mat)
  out
}

.coerce_expr_matrix <- function(x, gene_col = NULL,
                                collapse_duplicates = c("max_mean", "mean", "first"),
                                transform = c("auto", "none", "log2p1")) {
  collapse_duplicates <- match.arg(collapse_duplicates)
  transform <- match.arg(transform)

  if (is.data.frame(x)) {
    if (is.null(gene_col)) {
      gene_col <- .find_col(
        x,
        c("Gene", "gene", "Symbol", "symbol", "gene_symbol", "GeneSymbol",
          "Hugo_Symbol", "HUGO"),
        required = FALSE,
        label = "gene column"
      )
      if (is.null(gene_col) && !is.null(rownames(x))) {
        rn <- rownames(x)
        if (!all(rn %in% as.character(seq_len(nrow(x))))) {
          gene_col <- NULL
        }
      }
    }

    if (!is.null(gene_col)) {
      genes <- .clean_gene_symbols(x[[gene_col]])
      x[[gene_col]] <- NULL
      rownames(x) <- genes
    }
    x <- as.matrix(x)
  }

  if (!is.matrix(x)) stop("[ERROR] Expression input must be a matrix or data.frame.")
  storage.mode(x) <- "numeric"

  if (is.null(rownames(x))) stop("[ERROR] Expression matrix must have gene rownames or a gene column.")
  rownames(x) <- .clean_gene_symbols(rownames(x))
  x <- x[rownames(x) != "" & !is.na(rownames(x)), , drop = FALSE]
  x <- .collapse_gene_matrix(x, method = collapse_duplicates)

  if (transform == "auto") {
    finite_max <- suppressWarnings(max(x[is.finite(x)], na.rm = TRUE))
    transform <- if (is.finite(finite_max) && finite_max > 50) "log2p1" else "none"
  }
  if (transform == "log2p1") x <- log2(x + 1)

  x
}

.coerce_xcell_matrix <- function(x) {
  if (is.data.frame(x)) {
    cell_col <- .find_col(
      x,
      c("CellType", "cell_type", "Cell_Type", "cell", "Cell", "X", "Name"),
      required = FALSE,
      label = "cell type column"
    )
    if (is.null(cell_col)) {
      first_col <- x[[1]]
      if (!is.numeric(first_col)) cell_col <- colnames(x)[1]
    }
    if (!is.null(cell_col)) {
      rownames(x) <- as.character(x[[cell_col]])
      x[[cell_col]] <- NULL
    }
    x <- as.matrix(x)
  }
  if (!is.matrix(x)) stop("[ERROR] xCell input must be a matrix or data.frame.")
  storage.mode(x) <- "numeric"
  if (is.null(rownames(x))) stop("[ERROR] xCell matrix must have cell type rownames.")
  x
}

.write_manifest <- function(paths, output_path) {
  df <- data.frame(
    item = names(paths),
    path = unname(vapply(paths, function(x) ifelse(is.null(x), "", x), character(1))),
    exists = unname(vapply(paths, function(x) !is.null(x) && file.exists(x), logical(1))),
    stringsAsFactors = FALSE
  )
  utils::write.table(df, output_path, sep = "\t", quote = FALSE, row.names = FALSE)
  invisible(df)
}

# ---- Project scaffold --------------------------------------------------------

#' Initialize an external-validation project directory.
#'
#' @param project_dir Output directory for one external validation project.
#' @return Named list of created directories.
init_external_project <- function(project_dir) {
  project_dir <- .mkdir(project_dir)
  dirs <- list(
    project = project_dir,
    raw = .mkdir(file.path(project_dir, "raw")),
    deg = .mkdir(file.path(project_dir, "deg")),
    bulk = .mkdir(file.path(project_dir, "bulk")),
    xcell = .mkdir(file.path(project_dir, "xcell")),
    scrna = .mkdir(file.path(project_dir, "scrna")),
    tcga = .mkdir(file.path(project_dir, "tcga")),
    output = .mkdir(file.path(project_dir, "layer1_output"))
  )
  invisible(dirs)
}

# ---- DEG adapter -------------------------------------------------------------

#' Convert an external DEG table to CrossMet-PMN format.
prepare_external_deg <- function(deg_file,
                                 output_dir,
                                 gene_col = NULL,
                                 logfc_col = NULL,
                                 fdr_col = NULL,
                                 output_name = "deg_input.csv") {
  .mkdir(output_dir)
  deg <- .read_any_table(deg_file)
  if (!is.data.frame(deg)) stop("[ERROR] DEG input must be a data.frame-like table.")

  gene_col <- if (is.null(gene_col)) {
    .find_col(deg, c("Gene", "gene", "Symbol", "gene_symbol", "Hugo_Symbol"), label = "gene column")
  } else gene_col
  logfc_col <- if (is.null(logfc_col)) {
    .find_col(deg, c("logFC", "log2FoldChange", "avg_log2FC", "avg_logFC", "LFC"), label = "logFC column")
  } else logfc_col
  fdr_col <- if (is.null(fdr_col)) {
    .find_col(deg, c("adj.P.Val", "padj", "FDR", "qvalue", "adj_p_val", "p_val_adj"), label = "FDR column")
  } else fdr_col

  out <- data.frame(
    Gene = .clean_gene_symbols(deg[[gene_col]]),
    logFC = as.numeric(deg[[logfc_col]]),
    adj.P.Val = as.numeric(deg[[fdr_col]]),
    stringsAsFactors = FALSE
  )
  out <- out[!is.na(out$Gene) & out$Gene != "" &
               is.finite(out$logFC) & is.finite(out$adj.P.Val), , drop = FALSE]
  out <- out[!duplicated(out$Gene), , drop = FALSE]

  if (nrow(out) < 5) stop("[ERROR] DEG table has fewer than 5 valid genes after cleaning.")

  output_path <- file.path(output_dir, output_name)
  utils::write.csv(out, output_path, row.names = FALSE)
  message(sprintf("[OK] DEG interface: %s (%d genes)", output_path, nrow(out)))
  invisible(output_path)
}

# ---- Bulk expression and metadata adapters ----------------------------------

#' Convert external bulk expression and metadata to Layer 1 RDS files.
prepare_external_bulk <- function(expr_file,
                                  metadata_file,
                                  output_dir,
                                  expr_gene_col = NULL,
                                  sample_id_col = NULL,
                                  group_col = NULL,
                                  collapse_duplicates = c("max_mean", "mean", "first"),
                                  transform = c("auto", "none", "log2p1"),
                                  expr_output_name = "expr_symbol.rds",
                                  meta_output_name = "metadata.rds") {
  .mkdir(output_dir)
  collapse_duplicates <- match.arg(collapse_duplicates)
  transform <- match.arg(transform)

  expr_raw <- .read_any_table(expr_file, check_names = FALSE)
  expr <- .coerce_expr_matrix(
    expr_raw,
    gene_col = expr_gene_col,
    collapse_duplicates = collapse_duplicates,
    transform = transform
  )

  meta <- .read_any_table(metadata_file)
  if (!is.data.frame(meta)) stop("[ERROR] metadata_file must be a data.frame-like table.")
  sample_id_col <- if (is.null(sample_id_col)) {
    .find_col(meta, c("SampleID", "sample_id", "Sample", "sample", "ID", "Run", "GSM"), label = "sample ID column")
  } else sample_id_col
  group_col <- if (is.null(group_col)) {
    .find_col(meta, c("Group", "group", "Condition", "condition", "Tissue", "tissue", "Phenotype"), label = "group column")
  } else group_col

  meta$SampleID <- as.character(meta[[sample_id_col]])
  meta$Group <- as.character(meta[[group_col]])
  meta <- meta[!is.na(meta$SampleID) & meta$SampleID != "", , drop = FALSE]
  meta <- meta[!duplicated(meta$SampleID), , drop = FALSE]

  common <- intersect(colnames(expr), meta$SampleID)
  if (length(common) < 5) {
    stop(sprintf(
      "[ERROR] Only %d samples overlap between expression matrix and metadata. Check sample names.",
      length(common)
    ))
  }
  expr <- expr[, common, drop = FALSE]
  meta <- meta[match(common, meta$SampleID), , drop = FALSE]

  expr_path <- file.path(output_dir, expr_output_name)
  meta_path <- file.path(output_dir, meta_output_name)
  saveRDS(expr, expr_path)
  saveRDS(meta, meta_path)

  message(sprintf("[OK] Bulk expression interface: %s (%d genes x %d samples)",
                  expr_path, nrow(expr), ncol(expr)))
  message(sprintf("[OK] Metadata interface: %s (%d samples; groups: %s)",
                  meta_path, nrow(meta), paste(names(table(meta$Group)), collapse = ", ")))

  invisible(list(expr_path = expr_path, meta_path = meta_path))
}

# ---- xCell adapter -----------------------------------------------------------

#' Prepare xCell scores from an existing matrix or by running xCell.
prepare_external_xcell <- function(output_dir,
                                   xcell_file = NULL,
                                   expr_path = NULL,
                                   metadata_path = NULL,
                                   groups = NULL,
                                   run_xcell = FALSE,
                                   rnaseq = TRUE,
                                   output_name = "xcell_scores.rds") {
  .mkdir(output_dir)
  output_path <- file.path(output_dir, output_name)

  if (!is.null(xcell_file)) {
    xcell_scores <- .read_any_table(xcell_file, check_names = FALSE)
    xcell_scores <- .coerce_xcell_matrix(xcell_scores)
    saveRDS(xcell_scores, output_path)
    message(sprintf("[OK] xCell interface copied: %s (%d cell types x %d samples)",
                    output_path, nrow(xcell_scores), ncol(xcell_scores)))
    return(invisible(output_path))
  }

  if (!run_xcell) {
    message("[SKIP] xCell not provided and run_xcell=FALSE.")
    return(invisible(NULL))
  }
  if (!requireNamespace("xCell", quietly = TRUE)) {
    stop("[ERROR] xCell package is required when run_xcell=TRUE.")
  }
  if (is.null(expr_path) || is.null(metadata_path)) {
    stop("[ERROR] expr_path and metadata_path are required when run_xcell=TRUE.")
  }

  expr <- readRDS(expr_path)
  meta <- readRDS(metadata_path)
  if (!is.null(groups)) {
    samples <- meta$SampleID[meta$Group %in% groups]
  } else {
    samples <- meta$SampleID
  }
  samples <- intersect(samples, colnames(expr))
  if (length(samples) < 5) stop("[ERROR] Fewer than 5 samples available for xCell.")

  message(sprintf("[INFO] Running xCell on %d samples...", length(samples)))
  xcell_scores <- xCell::xCellAnalysis(expr = expr[, samples, drop = FALSE],
                                       rnaseq = rnaseq,
                                       parallel.sz = 1)
  saveRDS(xcell_scores, output_path)
  message(sprintf("[OK] xCell interface: %s (%d cell types x %d samples)",
                  output_path, nrow(xcell_scores), ncol(xcell_scores)))
  invisible(output_path)
}

# ---- scRNA adapter -----------------------------------------------------------

#' Prepare a source-organ Seurat object for S_cell.
prepare_external_scrna <- function(output_dir,
                                   seurat_rds = NULL,
                                   tenx_dir = NULL,
                                   counts_file = NULL,
                                   cell_metadata_file = NULL,
                                   cell_id_col = NULL,
                                   celltype_col = "Cell_type",
                                   output_name = "source_seurat.rds",
                                   min_cells = 3,
                                   min_features = 200,
                                   normalize = TRUE) {
  .mkdir(output_dir)
  output_path <- file.path(output_dir, output_name)

  if (is.null(seurat_rds) && is.null(tenx_dir) && is.null(counts_file)) {
    message("[SKIP] scRNA not provided.")
    return(invisible(NULL))
  }

  if (!requireNamespace("Seurat", quietly = TRUE)) {
    stop("[ERROR] Seurat package is required for scRNA adapter.")
  }

  if (!is.null(seurat_rds)) {
    obj <- readRDS(seurat_rds)
    if (!inherits(obj, "Seurat")) stop("[ERROR] seurat_rds is not a Seurat object.")
    if (!celltype_col %in% colnames(obj@meta.data)) {
      stop(sprintf("[ERROR] Metadata column '%s' not found in Seurat object.", celltype_col))
    }
    saveRDS(obj, output_path)
    message(sprintf("[OK] scRNA interface copied: %s (%d genes x %d cells)",
                    output_path, nrow(obj), ncol(obj)))
    return(invisible(output_path))
  }

  counts <- NULL
  if (!is.null(tenx_dir)) {
    counts <- Seurat::Read10X(data.dir = tenx_dir)
    if (is.list(counts)) counts <- counts[[1]]
  } else if (!is.null(counts_file)) {
    counts_raw <- .read_any_table(counts_file, check_names = FALSE)
    counts <- .coerce_expr_matrix(counts_raw, transform = "none", collapse_duplicates = "max_mean")
  }

  obj <- Seurat::CreateSeuratObject(
    counts = counts,
    min.cells = min_cells,
    min.features = min_features
  )

  if (!is.null(cell_metadata_file)) {
    meta <- .read_any_table(cell_metadata_file)
    cell_id_col <- if (is.null(cell_id_col)) {
      .find_col(meta, c("CellID", "cell_id", "barcode", "Barcode", "cell", "Cell"), label = "cell ID column")
    } else cell_id_col
    if (!celltype_col %in% colnames(meta)) {
      stop(sprintf("[ERROR] celltype_col '%s' not found in cell metadata.", celltype_col))
    }
    rownames(meta) <- as.character(meta[[cell_id_col]])
    common_cells <- intersect(colnames(obj), rownames(meta))
    if (length(common_cells) == 0) stop("[ERROR] No cells overlap between counts and cell metadata.")
    obj <- subset(obj, cells = common_cells)
    obj <- Seurat::AddMetaData(obj, metadata = meta[colnames(obj), celltype_col, drop = TRUE],
                               col.name = celltype_col)
  }

  if (!celltype_col %in% colnames(obj@meta.data)) {
    stop(sprintf("[ERROR] Metadata column '%s' is required for S_cell.", celltype_col))
  }
  if (normalize) {
    obj <- Seurat::NormalizeData(obj, normalization.method = "LogNormalize",
                                 scale.factor = 10000, verbose = FALSE)
  }

  saveRDS(obj, output_path)
  message(sprintf("[OK] scRNA interface: %s (%d genes x %d cells)",
                  output_path, nrow(obj), ncol(obj)))
  invisible(output_path)
}

# ---- TCGA adapter ------------------------------------------------------------

#' Build or register a TCGA model_df for S_driver.
prepare_external_tcga <- function(output_dir,
                                  gene_list,
                                  tcga_projects = NULL,
                                  model_df_file = NULL,
                                  output_name = NULL,
                                  data_dir = "GDCdata") {
  .mkdir(output_dir)

  if (!is.null(model_df_file)) {
    model_df <- readRDS(model_df_file)
    required <- c("SampleID", "time", "status")
    missing <- setdiff(required, colnames(model_df))
    if (length(missing) > 0) stop("[ERROR] model_df missing columns: ", paste(missing, collapse = ", "))
    output_path <- file.path(output_dir, ifelse(is.null(output_name), basename(model_df_file), output_name))
    saveRDS(model_df, output_path)
    message(sprintf("[OK] TCGA interface copied: %s (%d samples)", output_path, nrow(model_df)))
    return(invisible(output_path))
  }

  if (is.null(tcga_projects)) {
    message("[SKIP] TCGA model not provided.")
    return(invisible(NULL))
  }

  source(file.path(.ADAPTER_SCRIPT_DIR, "03_Build_Custom_TCGA_Model.R"))
  output_path <- file.path(
    output_dir,
    ifelse(is.null(output_name),
           paste0("model_df_", paste(gsub("^TCGA-", "", tcga_projects), collapse = "_"), ".rds"),
           output_name)
  )
  build_custom_TCGA_model(
    gene_list = gene_list,
    tcga_projects = tcga_projects,
    output_path = output_path,
    data_dir = data_dir
  )
  invisible(output_path)
}

# ---- Interface validation and orchestration ---------------------------------

#' Validate a standardized external project directory.
validate_external_project <- function(project_dir,
                                      target_group = NULL,
                                      require_scrna = FALSE,
                                      require_tcga = FALSE,
                                      write_manifest = TRUE) {
  paths <- list(
    deg = file.path(project_dir, "deg", "deg_input.csv"),
    expr = file.path(project_dir, "bulk", "expr_symbol.rds"),
    metadata = file.path(project_dir, "bulk", "metadata.rds"),
    xcell = file.path(project_dir, "xcell", "xcell_scores.rds"),
    scrna = file.path(project_dir, "scrna", "source_seurat.rds"),
    tcga = Sys.glob(file.path(project_dir, "tcga", "model_df*.rds"))[1]
  )

  checks <- list()
  checks$deg_exists <- file.exists(paths$deg)
  checks$expr_exists <- file.exists(paths$expr)
  checks$metadata_exists <- file.exists(paths$metadata)
  checks$xcell_exists <- file.exists(paths$xcell)
  checks$scrna_exists <- file.exists(paths$scrna)
  checks$tcga_exists <- !is.na(paths$tcga) && file.exists(paths$tcga)

  if (checks$deg_exists) {
    deg <- utils::read.csv(paths$deg)
    checks$deg_format <- all(c("Gene", "logFC", "adj.P.Val") %in% colnames(deg))
    checks$n_deg <- nrow(deg)
  }
  if (checks$expr_exists && checks$metadata_exists) {
    expr <- readRDS(paths$expr)
    meta <- readRDS(paths$metadata)
    checks$expr_meta_overlap <- length(intersect(colnames(expr), meta$SampleID))
    if (!is.null(target_group)) checks$target_group_n <- sum(meta$Group == target_group, na.rm = TRUE)
  }

  required_ok <- checks$deg_exists && checks$expr_exists && checks$metadata_exists && checks$xcell_exists
  if (require_scrna) required_ok <- required_ok && checks$scrna_exists
  if (require_tcga) required_ok <- required_ok && checks$tcga_exists
  checks$ready <- isTRUE(required_ok)

  if (write_manifest) {
    manifest_path <- file.path(project_dir, "adapter_manifest.tsv")
    .write_manifest(paths, manifest_path)
    checks$manifest <- manifest_path
  }

  class(checks) <- c("crossmet_adapter_checks", class(checks))
  checks
}

print.crossmet_adapter_checks <- function(x, ...) {
  cat("CrossMet-PMN external adapter checks\n")
  for (nm in names(x)) {
    cat(sprintf("  %-22s %s\n", nm, paste(x[[nm]], collapse = ",")))
  }
  invisible(x)
}

#' One-call adapter for a common external validation project.
prepare_external_project <- function(project_dir,
                                     deg_file,
                                     expr_file = NULL,
                                     metadata_file = NULL,
                                     xcell_file = NULL,
                                     run_xcell = FALSE,
                                     scRNA_file = NULL,
                                     tenx_dir = NULL,
                                     counts_file = NULL,
                                     cell_metadata_file = NULL,
                                     tcga_model_file = NULL,
                                     tcga_projects = NULL,
                                     target_group = NULL,
                                     gene_col = NULL,
                                     logfc_col = NULL,
                                     fdr_col = NULL,
                                     expr_gene_col = NULL,
                                     sample_id_col = NULL,
                                     group_col = NULL,
                                     celltype_col = "Cell_type",
                                     rnaseq_xcell = TRUE,
                                     data_dir = "GDCdata") {
  dirs <- init_external_project(project_dir)

  deg_path <- prepare_external_deg(
    deg_file = deg_file,
    output_dir = dirs$deg,
    gene_col = gene_col,
    logfc_col = logfc_col,
    fdr_col = fdr_col
  )
  deg_df <- utils::read.csv(deg_path)

  bulk_paths <- list(expr_path = NULL, meta_path = NULL)
  if (!is.null(expr_file) && !is.null(metadata_file)) {
    bulk_paths <- prepare_external_bulk(
      expr_file = expr_file,
      metadata_file = metadata_file,
      output_dir = dirs$bulk,
      expr_gene_col = expr_gene_col,
      sample_id_col = sample_id_col,
      group_col = group_col
    )
  }

  xcell_path <- prepare_external_xcell(
    output_dir = dirs$xcell,
    xcell_file = xcell_file,
    expr_path = bulk_paths$expr_path,
    metadata_path = bulk_paths$meta_path,
    groups = target_group,
    run_xcell = run_xcell,
    rnaseq = rnaseq_xcell
  )

  scrna_path <- prepare_external_scrna(
    output_dir = dirs$scrna,
    seurat_rds = scRNA_file,
    tenx_dir = tenx_dir,
    counts_file = counts_file,
    cell_metadata_file = cell_metadata_file,
    celltype_col = celltype_col
  )

  tcga_path <- prepare_external_tcga(
    output_dir = dirs$tcga,
    gene_list = deg_df$Gene,
    tcga_projects = tcga_projects,
    model_df_file = tcga_model_file,
    data_dir = data_dir
  )

  paths <- list(
    project_dir = dirs$project,
    deg_path = deg_path,
    expr_path = bulk_paths$expr_path,
    meta_path = bulk_paths$meta_path,
    xcell_path = xcell_path,
    scRNA_path = scrna_path,
    tcga_path = tcga_path,
    output_dir = dirs$output
  )

  .write_manifest(paths, file.path(dirs$project, "adapter_manifest.tsv"))
  message("[OK] External project interface prepared: ", dirs$project)
  invisible(paths)
}

# =============================================================================
# End of 04_External_Data_Adapter.R
# =============================================================================
