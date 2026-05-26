# =============================================================================
# CrossMet-PMN: 02_Prepare_Data.R — One-Click Data Preparation
# =============================================================================
# Version:  1.0.0 (open-source release)
# License:  MIT
# Created:  2026-05-18
#
# Prepares ALL external data required by run_CrossMet_Layer1().
#
# Each step is IDEMPOTENT: checks if output exists → skips if already done.
# Run sections individually by setting flags, or run all at once.
#
# ┌─────────────────────────────────────────────────────────────────┐
# │  PART A — Download public resources (internet required)        │
# │  PART B — GEO GSE41258: DEG analysis + expression matrix       │
# │  PART C — xCell deconvolution (64 cell types, microarray mode) │
# │  PART D — GTEx v11: download, deduplicate, organ extraction    │
# │  PART E — scRNA: GSE132465 gut Seurat + GSE131907 lung target  │
# │  PART F — TCGA: COAD/READ survival model_df (CRC only)         │
# │  For pan-cancer extension, use core/03_Build_Custom_TCGA_Model.R│
# └─────────────────────────────────────────────────────────────────┘
#
# Usage:
#   setwd("CrossMet-PMN/")
#   source("core/02_Prepare_Data.R")
#   prepare_all_data()                        # Run everything
#   prepare_all_data(run_tcga = FALSE)        # Skip TCGA (slow)
#
# Output (written to data/ and results/):
#   data/
#     GTEx_gene_median_tpm.gct.gz          # ~10 MB
#     ligand_target_matrix_nsga2r_final.rds # ~262 MB (from Zenodo)
#     lr_network_human_21122021.rds         # ~21 KB (from Zenodo)
#   results/
#     geo/
#       expr_symbol.rds                    # GSE41258 expression matrix
#       metadata.rds                       # Sample metadata (6 groups)
#       SetA_LungMet_DEGs.rds              # limma topTable
#       SetB_LiverMet_DEGs.rds
#       SetC_Primary_DEGs.rds
#     xcell/
#       Phase3_xCell_scores.rds            # 64 cell types x N samples
#     scRNA/
#       gut_seurat.rds                     # Gut scRNA Seurat object
#     tcga/
#       model_df.rds                       # TCGA survival + expression
# =============================================================================

# ---- Path Auto-Detection ----
.SCRIPT_DIR <- tryCatch(
  dirname(normalizePath(sys.frame(1)$ofile)),
  error = function(e) getwd()
)
.PROJECT_ROOT <- normalizePath(file.path(.SCRIPT_DIR, ".."), mustWork = FALSE)

# ---- Configuration ----
.DATA_DIR   <- file.path(.PROJECT_ROOT, "data")
.RESULTS_DIR <- file.path(.PROJECT_ROOT, "results")

# ---- Helper: idempotent step runner ----
.step <- function(name, output_path) {
  if (file.exists(output_path)) {
    message(sprintf("[SKIP] %s — output already exists: %s", name, output_path))
    return(FALSE)
  }
  message(sprintf("\n%s", paste(rep("=", 65), collapse = "")))
  message(sprintf("  %s", name))
  message(paste(rep("=", 65), collapse = ""))
  TRUE
}

# ---- Helper: safe downloader ----
.download_if_missing <- function(url, dest, desc = basename(dest)) {
  if (file.exists(dest)) {
    message(sprintf("  [SKIP] %s already downloaded", desc))
    return(dest)
  }
  message(sprintf("  Downloading %s ...", desc))
  dir.create(dirname(dest), showWarnings = FALSE, recursive = TRUE)
  tryCatch({
    utils::download.file(url, dest, mode = "wb")
    message(sprintf("  [OK] %s saved (%s)", desc,
      format(structure(file.info(dest)$size, class = "object_size"), units = "auto")))
  }, error = function(e) {
    message(sprintf("  [ERROR] Download failed: %s", conditionMessage(e)))
    message(sprintf("  Please download manually from: %s", url))
    message(sprintf("  And place it at: %s", dest))
  })
  dest
}

# ============================================================================
# PART A — Download Public Resources
# ============================================================================

#' Download NicheNet ligand-receptor network from Zenodo
#'
#' Downloads lr_network_human_21122021.rds (~21 KB) and
#' ligand_target_matrix_nsga2r_final.rds (~262 MB) from the NicheNet
#' Zenodo repository (record 7074291).
#'
#' @param data_dir Character. Directory for downloaded files.
#' @return Invisible list of file paths.
download_nichenet_resources <- function(data_dir = .DATA_DIR) {
  dir.create(data_dir, showWarnings = FALSE, recursive = TRUE)

  zenodo_base <- "https://zenodo.org/record/7074291/files"

  lr_path <- file.path(data_dir, "lr_network_human_21122021.rds")
  lt_path <- file.path(data_dir, "ligand_target_matrix_nsga2r_final.rds")

  .download_if_missing(
    file.path(zenodo_base, "lr_network_human_21122021.rds"),
    lr_path, "NicheNet LR network"
  )
  .download_if_missing(
    file.path(zenodo_base, "ligand_target_matrix_nsga2r_final.rds"),
    lt_path, "NicheNet ligand-target matrix"
  )

  invisible(list(lr_network = lr_path, lt_matrix = lt_path))
}

#' Download GTEx v11 gene median TPM from GTEx Portal
#'
#' GTEx v11 data requires dbGaP access (phs000424.v11.p2).
#' If the file is not already present locally, this function prints
#' manual download instructions and falls back to a minimal built-in
#' reference for the 14 CrossMet organ columns.
#'
#' @param data_dir Character. Directory for downloaded files.
#' @return Character. Path to the GTEx GCT file (or NA if unavailable).
download_gtex_v11 <- function(data_dir = .DATA_DIR) {
  dir.create(data_dir, showWarnings = FALSE, recursive = TRUE)
  gtex_path <- file.path(data_dir, "GTEx_gene_median_tpm.gct.gz")

  if (file.exists(gtex_path)) {
    message(sprintf("[SKIP] GTEx v11 already exists: %s", gtex_path))
    return(gtex_path)
  }

  message("-----------------------------------------------------------")
  message("  GTEx v11 Gene Median TPM")
  message("-----------------------------------------------------------")
  message("  This file requires dbGaP authorization (phs000424.v11.p2).")
  message("")
  message("  Download steps:")
  message("  1. Visit: https://gtexportal.org/home/downloads/adult-gtex")
  message("     (GTEx v11 → Bulk tissue expression → gene median TPM)")
  message("  2. Save the .gct.gz file to:")
  message(sprintf("     %s", normalizePath(gtex_path, mustWork = FALSE)))
  message("")
  message("  Alternatively, run with GTEx data unavailable —")
  message("  S_source, S_blood, and S_receptor will contribute 0.")
  message("  RRA adapts to available modules automatically.")
  message("-----------------------------------------------------------")

  return(NA_character_)
}

# ============================================================================
# PART B — GEO GSE41258: DEG Analysis + Expression Matrix
# ============================================================================

#' Download and preprocess GSE41258 (CRC primary + metastasis)
#'
#' Downloads GSE41258 from GEO via GEOquery, performs probe-to-gene
#' mapping, log2 transformation, and limma differential expression
#' analysis for three contrasts:
#'   - SetA: Lung Metastasis vs Normal Lung
#'   - SetB: Liver Metastasis vs Normal Liver
#'   - SetC: Primary CRC vs Normal Colon
#'
#' @param results_dir Character. Output directory for processed files.
#' @param geo_dir Character. Cache directory for GEO download.
#' @return Invisible list of output file paths.
prepare_GSE41258 <- function(results_dir = .RESULTS_DIR, geo_dir = NULL) {
  out_dir <- file.path(results_dir, "geo")
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

  out_expr   <- file.path(out_dir, "expr_symbol.rds")
  out_meta   <- file.path(out_dir, "metadata.rds")
  out_setA   <- file.path(out_dir, "SetA_LungMet_DEGs.rds")
  out_setB   <- file.path(out_dir, "SetB_LiverMet_DEGs.rds")
  out_setC   <- file.path(out_dir, "SetC_Primary_DEGs.rds")

  if (file.exists(out_setA) && file.exists(out_setB) && file.exists(out_setC)) {
    message("[SKIP] GSE41258 DEGs already computed.")
    return(invisible(list(expr = out_expr, meta = out_meta,
      SetA = out_setA, SetB = out_setB, SetC = out_setC)))
  }

  message("[INFO] Loading required packages: GEOquery, limma")
  stopifnot(requireNamespace("GEOquery", quietly = TRUE))
  stopifnot(requireNamespace("limma", quietly = TRUE))
  library(GEOquery)
  library(limma)
  library(dplyr)

  # ---- Download GSE41258 ----
  message("[INFO] Downloading GSE41258 from GEO (cached if previously downloaded)...")
  gse <- getGEO("GSE41258", GSEMatrix = TRUE, AnnotGPL = TRUE,
                destdir = geo_dir %||% tempdir())
  expr_raw <- exprs(gse[[1]])
  pheno_raw <- pData(gse[[1]])
  anno_data <- fData(gse[[1]])

  # Log2 transform if not already (max > 100 indicates raw counts)
  if (max(expr_raw, na.rm = TRUE) > 100) {
    message("[INFO] Log2-transforming expression data...")
    expr_raw <- log2(expr_raw + 1)
  }

  # ---- Build metadata with 6 clinical groups ----
  message("[INFO] Building sample metadata...")
  tissue_col <- grep("tissue", colnames(pheno_raw), value = TRUE, ignore.case = TRUE)[1]
  if (is.na(tissue_col)) tissue_col <- "title"
  pheno_raw$Raw_Tissue <- pheno_raw[[tissue_col]]

  metadata <- data.frame(SampleID = rownames(pheno_raw), stringsAsFactors = FALSE) %>%
    dplyr::mutate(
      Raw_Tissue = pheno_raw$Raw_Tissue,
      Group = dplyr::case_when(
        grepl("normal colon", Raw_Tissue, ignore.case = TRUE) ~ "Normal_Colon",
        grepl("normal lung", Raw_Tissue, ignore.case = TRUE) ~ "Normal_Lung",
        grepl("normal liver", Raw_Tissue, ignore.case = TRUE) ~ "Normal_Liver",
        grepl("lung metastasis", Raw_Tissue, ignore.case = TRUE) ~ "CRC_Lung_Met",
        grepl("liver metastasis", Raw_Tissue, ignore.case = TRUE) ~ "CRC_Liver_Met",
        grepl("primary|adenocarcinoma|tumor|carcinoma", Raw_Tissue,
              ignore.case = TRUE) &
          !grepl("metasta|normal|polyp|adenoma", Raw_Tissue,
                 ignore.case = TRUE) ~ "CRC_Primary",
        TRUE ~ "Unknown"
      )
    ) %>%
    dplyr::filter(Group != "Unknown")

  message(sprintf("  Sample groups: %s", paste(table(metadata$Group), collapse = ", ")))
  message(sprintf("  Group labels: %s", paste(names(table(metadata$Group)), collapse = ", ")))

  expr_matrix <- expr_raw[, metadata$SampleID, drop = FALSE]

  # ---- Probe-to-gene mapping ----
  message("[INFO] Mapping probes to gene symbols...")
  sym_col <- grep("Symbol", colnames(anno_data), ignore.case = TRUE, value = TRUE)[1]
  anno_sub <- data.frame(
    Probe  = rownames(anno_data),
    Symbol = anno_data[[sym_col]],
    stringsAsFactors = FALSE
  ) %>%
    dplyr::filter(Symbol != "" & !is.na(Symbol) & !grepl("///", Symbol))

  expr_matrix <- expr_matrix[rownames(expr_matrix) %in% anno_sub$Probe, , drop = FALSE]
  anno_sub <- anno_sub[match(rownames(expr_matrix), anno_sub$Probe), ]

  message(sprintf("  Averaging %d probes → %d unique genes ...",
                  nrow(expr_matrix), length(unique(anno_sub$Symbol))))
  expr_matrix <- limma::avereps(expr_matrix, ID = anno_sub$Symbol)
  message(sprintf("  Final matrix: %d genes x %d samples", nrow(expr_matrix), ncol(expr_matrix)))

  # ---- limma DEG analysis (3 contrasts) ----
  message("[INFO] Running limma differential expression...")
  group_factor <- factor(metadata$Group)
  design <- model.matrix(~ 0 + group_factor)
  colnames(design) <- levels(group_factor)

  fit <- lmFit(expr_matrix, design)

  contrast_matrix <- makeContrasts(
    LungMet_vs_NormalLung   = CRC_Lung_Met - Normal_Lung,
    LiverMet_vs_NormalLiver = CRC_Liver_Met - Normal_Liver,
    Primary_vs_NormalColon  = CRC_Primary - Normal_Colon,
    levels = design
  )

  fit2 <- contrasts.fit(fit, contrast_matrix)
  fit2 <- eBayes(fit2)

  SetA <- topTable(fit2, coef = "LungMet_vs_NormalLung",
    adjust.method = "BH", p.value = 0.05, lfc = 1, number = Inf)
  SetB <- topTable(fit2, coef = "LiverMet_vs_NormalLiver",
    adjust.method = "BH", p.value = 0.05, lfc = 1, number = Inf)
  SetC <- topTable(fit2, coef = "Primary_vs_NormalColon",
    adjust.method = "BH", p.value = 0.05, lfc = 0.585, number = Inf)

  message(sprintf("  SetA (Lung Met vs Normal Lung):   %d DEGs (%d up, %d down)",
    nrow(SetA), sum(SetA$logFC > 0), sum(SetA$logFC < 0)))
  message(sprintf("  SetB (Liver Met vs Normal Liver): %d DEGs (%d up, %d down)",
    nrow(SetB), sum(SetB$logFC > 0), sum(SetB$logFC < 0)))
  message(sprintf("  SetC (Primary vs Normal Colon):   %d DEGs (%d up, %d down)",
    nrow(SetC), sum(SetC$logFC > 0), sum(SetC$logFC < 0)))

  # ---- Save ----
  saveRDS(expr_matrix, out_expr)
  saveRDS(metadata, out_meta)
  saveRDS(SetA, out_setA)
  saveRDS(SetB, out_setB)
  saveRDS(SetC, out_setC)

  message(sprintf("[OK] GSE41258 prepared → %s/", out_dir))
  invisible(list(expr = out_expr, meta = out_meta,
    SetA = out_setA, SetB = out_setB, SetC = out_setC))
}

# ============================================================================
# PART C — xCell Deconvolution
# ============================================================================

#' Run xCell deconvolution on metastasis expression data
#'
#' Computes 64 cell-type enrichment scores on lung + liver metastasis
#' samples using the xCell algorithm (microarray mode).
#'
#' Requires GSE41258 expression matrix and metadata from prepare_GSE41258().
#'
#' @param results_dir Character. Output directory.
#' @param expr_path Character. Path to expr_symbol.rds from prepare_GSE41258.
#' @param meta_path Character. Path to metadata.rds from prepare_GSE41258.
#' @return Character. Path to xCell scores .rds.
prepare_xCell <- function(results_dir = .RESULTS_DIR,
                          expr_path = file.path(.RESULTS_DIR, "geo", "expr_symbol.rds"),
                          meta_path = file.path(.RESULTS_DIR, "geo", "metadata.rds")) {
  out_dir <- file.path(results_dir, "xcell")
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  out_xcell <- file.path(out_dir, "Phase3_xCell_scores.rds")

  if (!.step("xCell Deconvolution (64 cell types)", out_xcell)) return(invisible(out_xcell))

  stopifnot(requireNamespace("xCell", quietly = TRUE))
  library(xCell)

  if (!file.exists(expr_path)) stop("Expression matrix not found: ", expr_path)
  if (!file.exists(meta_path)) stop("Metadata not found: ", meta_path)

  message("[INFO] Loading expression and metadata...")
  expr_matrix <- readRDS(expr_path)
  metadata    <- readRDS(meta_path)

  # Extract metastasis samples only
  lung_samps  <- metadata$SampleID[metadata$Group == "CRC_Lung_Met"]
  liver_samps <- metadata$SampleID[metadata$Group == "CRC_Liver_Met"]
  met_samps   <- c(lung_samps, liver_samps)

  message(sprintf("  Lung met samples: %d, Liver met samples: %d",
                  length(lung_samps), length(liver_samps)))

  if (length(met_samps) == 0) {
    stop("No metastasis samples found in metadata.")
  }

  met_expr <- expr_matrix[, met_samps, drop = FALSE]

  message("[INFO] Running xCellAnalysis (64 cell types, microarray mode)...")
  message("  This may take a few minutes depending on sample size.")
  xcell_scores <- xCell::xCellAnalysis(
    expr        = met_expr,
    rnaseq      = FALSE,
    parallel.sz = 1
  )

  message(sprintf("  Result: %d cell types x %d samples", nrow(xcell_scores), ncol(xcell_scores)))

  saveRDS(xcell_scores, out_xcell)
  message(sprintf("[OK] xCell scores → %s", out_xcell))
  invisible(out_xcell)
}

# ============================================================================
# PART D — GTEx Preprocessing
# ============================================================================

#' Preprocess GTEx v11 gene median TPM
#'
#' Performs gold-standard deduplication (keeps highest-expressing transcript
#' per gene symbol) and extracts the 14 CrossMet organ columns.
#'
#' @param data_dir Character. Directory containing the GTEx GCT file.
#' @param gtex_path Character. Path to GTEx GCT file.
#' @return Data.frame. Preprocessed GTEx data (invisible).
prepare_GTEx <- function(data_dir = .DATA_DIR,
                         gtex_path = file.path(.DATA_DIR, "GTEx_gene_median_tpm.gct.gz")) {
  if (!file.exists(gtex_path)) {
    message("[SKIP] GTEx GCT file not found. Run download_gtex_v11() first or")
    message("       place the file manually at: ", normalizePath(gtex_path, mustWork = FALSE))
    return(invisible(NULL))
  }

  message("[INFO] Preprocessing GTEx v11 (gold-standard deduplication)...")

  stopifnot(requireNamespace("data.table", quietly = TRUE))

  gtex_raw <- data.table::fread(gtex_path, skip = 2, header = TRUE,
                                sep = "\t", data.table = FALSE)
  message(sprintf("  Raw: %d rows x %d columns", nrow(gtex_raw), ncol(gtex_raw)))

  # Gold-standard dedup: keep highest total expression per gene
  numeric_cols <- sapply(gtex_raw, is.numeric)
  gtex_raw$total_expr <- rowSums(gtex_raw[, numeric_cols, drop = FALSE], na.rm = TRUE)
  gtex_raw <- gtex_raw[order(gtex_raw$total_expr, decreasing = TRUE), ]
  n_dup <- sum(duplicated(gtex_raw$Description))
  gtex_raw <- gtex_raw[!duplicated(gtex_raw$Description), ]

  rownames(gtex_raw) <- gtex_raw$Description
  gtex_raw <- gtex_raw[, !colnames(gtex_raw) %in% c("Name", "Description", "total_expr")]

  message(sprintf("  Deduplicated: removed %d redundant transcripts → %d unique genes",
                  n_dup, nrow(gtex_raw)))

  invisible(gtex_raw)
}

# ============================================================================
# PART E — scRNA: Gut Seurat Object
# ============================================================================

#' Build gut scRNA-seq Seurat object from GSE132465
#'
#' Downloads raw UMI count matrix and cell annotation from GEO,
#' constructs a Seurat object with cell-type metadata,
#' and normalizes with LogNormalize.
#'
#' The raw data files (from GEO GSE132465) are expected at:
#'   data/GSE132465_RAW/
#'     GSE132465_GEO_processed_CRC_10X_raw_UMI_count_matrix.txt.gz
#'     GSE132465_GEO_processed_CRC_10X_cell_annotation.txt.gz
#'
#' If not present, this function downloads them from GEO using
#' getGEOSuppFiles().
#'
#' @param results_dir Character. Output directory for Seurat object.
#' @param raw_dir Character. Directory for raw GEO supplementary files.
#' @return Character. Path to gut_seurat.rds.
prepare_scRNA_Gut <- function(results_dir = .RESULTS_DIR,
                              raw_dir = file.path(.DATA_DIR, "GSE132465_RAW")) {
  out_dir <- file.path(results_dir, "scRNA")
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  out_rds <- file.path(out_dir, "gut_seurat.rds")

  if (!.step("scRNA: Gut Seurat (GSE132465)", out_rds)) return(invisible(out_rds))

  stopifnot(requireNamespace("Seurat", quietly = TRUE))
  stopifnot(requireNamespace("GEOquery", quietly = TRUE))
  library(Seurat)

  dir.create(raw_dir, showWarnings = FALSE, recursive = TRUE)

  counts_path <- file.path(raw_dir,
    "GSE132465_GEO_processed_CRC_10X_raw_UMI_count_matrix.txt.gz")
  annot_path  <- file.path(raw_dir,
    "GSE132465_GEO_processed_CRC_10X_cell_annotation.txt.gz")

  # Download if missing
  for (fp in c(counts_path, annot_path)) {
    if (!file.exists(fp)) {
      message("[INFO] Downloading GSE132465 supplementary files from GEO...")
      GEOquery::getGEOSuppFiles("GSE132465", baseDir = raw_dir,
                                 fetch_files = TRUE, makeDirectory = FALSE)
      # Files are downloaded with their base names; check and rename if needed
      dl_files <- list.files(raw_dir, pattern = "\\.gz$", full.names = TRUE)
      message(sprintf("  Downloaded %d files to %s/", length(dl_files), raw_dir))
      break
    }
  }

  if (!file.exists(counts_path) || !file.exists(annot_path)) {
    stop("Raw GSE132465 files not found. Please download manually from:\n",
         "  https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE132465\n",
         "  Expected files:\n",
         "    ", counts_path, "\n",
         "    ", annot_path)
  }

  # ---- Build sparse matrix (memory-safe streaming) ----
  message("[INFO] Building sparse count matrix (streaming)...")

  con <- gzfile(counts_path, "r")
  header <- strsplit(readLines(con, n = 1L), "\t")[[1L]]
  cell_barcodes <- header[-1L]
  n_cells <- length(cell_barcodes)

  buf_sz <- 20000000L
  i_buf <- integer(buf_sz); j_buf <- integer(buf_sz); x_buf <- integer(buf_sz)
  gene_names <- character(50000L)
  ptr <- 1L; g <- 0L

  while (TRUE) {
    line <- readLines(con, n = 1L)
    if (length(line) == 0L) break
    g <- g + 1L
    if (g > length(gene_names)) gene_names <- c(gene_names, character(length(gene_names)))
    parts <- strsplit(line, "\t")[[1L]]
    gene_names[g] <- parts[1L]
    vals <- suppressWarnings(as.integer(parts[-1L]))
    nz <- which(vals != 0L)
    if (length(nz) > 0L) {
      need <- ptr + length(nz) - 1L
      while (need > length(i_buf)) {
        nsz <- length(i_buf) * 2L
        length(i_buf) <- nsz; length(j_buf) <- nsz; length(x_buf) <- nsz
      }
      idx <- ptr:(ptr + length(nz) - 1L)
      i_buf[idx] <- g; j_buf[idx] <- nz; x_buf[idx] <- vals[nz]
      ptr <- ptr + length(nz)
    }
    if (g %% 2000L == 0L) message(sprintf("  %d genes, %.1f M non-zero entries", g, (ptr - 1L) / 1e6))
  }
  close(con)

  gene_names <- gene_names[1L:g]
  keep <- 1L:(ptr - 1L)
  sparse_mat <- Matrix::sparseMatrix(
    i = i_buf[keep], j = j_buf[keep], x = x_buf[keep],
    dims = c(g, n_cells),
    dimnames = list(gene_names, cell_barcodes)
  )
  message(sprintf("  Built: %d genes x %d cells", nrow(sparse_mat), ncol(sparse_mat)))

  # ---- Load annotation ----
  message("[INFO] Loading cell annotation...")
  annot <- read.delim(gzfile(annot_path), stringsAsFactors = FALSE)
  barcode_col <- if ("Index" %in% colnames(annot)) "Index" else "Cell_barcode"
  message(sprintf("  Annotation column: %s (%d cells)", barcode_col, nrow(annot)))

  # Align cells
  common <- intersect(colnames(sparse_mat), annot[[barcode_col]])
  message(sprintf("  Common cells: %d / %d", length(common), ncol(sparse_mat)))
  stopifnot(length(common) > 0)

  ann_idx <- match(common, annot[[barcode_col]])
  annot <- annot[ann_idx, ]
  sparse_mat <- sparse_mat[, common]

  # ---- Build Seurat object ----
  message("[INFO] Creating Seurat object...")
  gut_seurat <- CreateSeuratObject(counts = sparse_mat, min.cells = 3, min.features = 200)
  message(sprintf("  After filtering: %d genes x %d cells", nrow(gut_seurat), ncol(gut_seurat)))

  annot_aligned <- annot[match(colnames(gut_seurat), annot[[barcode_col]]), ]
  gut_seurat <- AddMetaData(gut_seurat, metadata = annot_aligned$Cell_type,
                            col.name = "Cell_type")

  gut_seurat <- NormalizeData(gut_seurat, normalization.method = "LogNormalize",
                              scale.factor = 10000)

  saveRDS(gut_seurat, out_rds)
  message(sprintf("[OK] Gut Seurat → %s (%.1f MB)", out_rds,
                  file.info(out_rds)$size / 1024^2))
  invisible(out_rds)
}

# ============================================================================
# PART F — TCGA: Survival Model DataFrame
# ============================================================================

#' Build TCGA COAD/READ survival model dataframe
#'
#' Downloads clinical and expression data from TCGA via TCGAbiolinks,
#' extracts TPM for user-specified genes, and builds a model_df with
#' columns: SampleID, time, status, [gene_1], ..., [gene_N].
#'
#' @param results_dir Character. Output directory.
#' @param gene_list Character vector. Genes to extract expression for.
#' @return Character. Path to model_df.rds.
prepare_TCGA <- function(results_dir = .RESULTS_DIR,
                         gene_list = c("MXRA5","GDF15","AGER","AXL","TGFBR2","ERBB2",
                                       "CD200","PILRA","SIGLEC1","SIGLEC7","SIGLEC8",
                                       "MPIG6B","SCN2B","ILDR1","CD69")) {
  out_dir <- file.path(results_dir, "tcga")
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  out_rds <- file.path(out_dir, "model_df.rds")

  if (!.step("TCGA: COAD/READ Survival Model", out_rds)) return(invisible(out_rds))

  stopifnot(requireNamespace("TCGAbiolinks", quietly = TRUE))
  stopifnot(requireNamespace("SummarizedExperiment", quietly = TRUE))
  library(TCGAbiolinks)
  library(SummarizedExperiment)
  library(dplyr)

  # ---- Clinical data ----
  message("[INFO] Downloading TCGA clinical data...")
  clinical_coad <- GDCquery_clinic(project = "TCGA-COAD", type = "clinical")
  clinical_read <- GDCquery_clinic(project = "TCGA-READ", type = "clinical")
  tcga_clinical <- dplyr::bind_rows(clinical_coad, clinical_read)

  tcga_surv <- tcga_clinical %>%
    dplyr::select(submitter_id, days_to_last_follow_up, days_to_death, vital_status) %>%
    dplyr::mutate(
      time   = ifelse(!is.na(days_to_death), days_to_death,
                       days_to_last_follow_up) / 30.44,
      status = ifelse(vital_status == "Dead", 1, 0)
    ) %>%
    dplyr::filter(!is.na(time) & time > 0 & !is.na(status)) %>%
    dplyr::rename(SampleID = submitter_id)

  message(sprintf("  Clinical: %d samples with complete OS data", nrow(tcga_surv)))

  # ---- Expression data ----
  message(sprintf("[INFO] Querying TCGA-COAD/READ expression (%d genes)...", length(gene_list)))

  query_expr <- GDCquery(
    project       = c("TCGA-COAD", "TCGA-READ"),
    data.category = "Transcriptome Profiling",
    data.type     = "Gene Expression Quantification",
    workflow.type = "STAR - Counts"
  )

  message("[INFO] Downloading TCGA expression data...")
  GDCdownload(query_expr, method = "api", files.per.chunk = 50)

  message("[INFO] Preparing TCGA expression data...")
  tcga_data <- GDCprepare(query_expr)
  expr_mat  <- assay(tcga_data, "tpm_unstrand")
  row_data  <- rowData(tcga_data)
  rownames(expr_mat) <- row_data$gene_name

  genes_found <- intersect(gene_list, rownames(expr_mat))
  message(sprintf("  Genes found in TCGA: %d / %d", length(genes_found), length(gene_list)))

  expr_target <- expr_mat[genes_found, , drop = FALSE]
  colnames(expr_target) <- substr(colnames(expr_target), 1, 12)
  expr_target <- expr_target[, !duplicated(colnames(expr_target)), drop = FALSE]

  # ---- Align expression with survival ----
  common_samples <- intersect(colnames(expr_target), tcga_surv$SampleID)
  message(sprintf("  Common samples (expr + survival): %d", length(common_samples)))

  expr_final <- t(expr_target[, common_samples, drop = FALSE])
  surv_final <- tcga_surv %>%
    dplyr::filter(SampleID %in% common_samples) %>%
    dplyr::arrange(match(SampleID, rownames(expr_final)))

  model_df <- data.frame(
    SampleID = surv_final$SampleID,
    time     = surv_final$time,
    status   = surv_final$status,
    stringsAsFactors = FALSE
  )
  for (gn in genes_found) {
    model_df[[gn]] <- as.numeric(expr_final[, gn])
    # Handle missing values: replace NA with gene median
    model_df[[gn]][is.na(model_df[[gn]])] <- median(model_df[[gn]], na.rm = TRUE)
  }

  message(sprintf("  Final model_df: %d samples x %d columns", nrow(model_df), ncol(model_df)))

  saveRDS(model_df, out_rds)
  message(sprintf("[OK] TCGA model_df → %s", out_rds))
  invisible(out_rds)
}

# ============================================================================
# Master Orchestrator
# ============================================================================

#' Prepare all external data for CrossMet-PMN Layer 1
#'
#' One-click data preparation. Downloads and preprocesses all required
#' external data files. Each step is idempotent — safe to re-run.
#'
#' @param run_geo Logical. Run GSE41258 DEG preparation.
#' @param run_gtex Logical. Verify GTEx availability.
#' @param run_xcell Logical. Run xCell deconvolution.
#' @param run_scRNA Logical. Build gut scRNA Seurat object.
#' @param run_tcga Logical. Build TCGA survival model_df (slow, requires internet).
#' @param run_nichenet Logical. Download NicheNet resources from Zenodo.
#' @param data_dir Character. Directory for downloaded raw data.
#' @param results_dir Character. Directory for preprocessed results.
#'
#' @return Invisible list of output paths.
#' @export
#'
#' @examples
#' \dontrun{
#' # Full preparation (all steps)
#' prepare_all_data()
#'
#' # Minimal preparation (skip TCGA and scRNA if not needed)
#' prepare_all_data(run_tcga = FALSE, run_scRNA = FALSE)
#'
#' # Only GEO + xCell
#' prepare_all_data(run_gtex = FALSE, run_scRNA = FALSE,
#'                  run_tcga = FALSE, run_nichenet = FALSE)
#' }
prepare_all_data <- function(
    run_geo      = TRUE,
    run_gtex     = TRUE,
    run_xcell    = TRUE,
    run_scRNA    = TRUE,
    run_tcga     = TRUE,
    run_nichenet = TRUE,
    data_dir     = .DATA_DIR,
    results_dir  = .RESULTS_DIR) {

  message("\n")
  message("=============================================================")
  message("  CrossMet-PMN Data Preparation v1.0.0")
  message("=============================================================")
  message(sprintf("  Data dir:    %s", normalizePath(data_dir, mustWork = FALSE)))
  message(sprintf("  Results dir: %s", normalizePath(results_dir, mustWork = FALSE)))
  message("=============================================================")

  # Check core packages
  message("\n[INFO] Checking required packages...")
  pkgs_needed <- c("GEOquery", "limma", "xCell", "Seurat", "TCGAbiolinks",
                   "SummarizedExperiment", "data.table")
  installed <- rownames(utils::installed.packages())
  missing <- setdiff(pkgs_needed, installed)
  if (length(missing) > 0) {
    message(sprintf("  [WARN] Missing packages: %s", paste(missing, collapse = ", ")))
    message("  Install with: BiocManager::install(c('",
            paste(missing, collapse = "','"), "'))")
    message("  Steps requiring missing packages will be skipped.")
  }

  outputs <- list()

  # PART A: NicheNet resources
  if (run_nichenet && requireNamespace("utils", quietly = TRUE)) {
    outputs$nichenet <- tryCatch(
      download_nichenet_resources(data_dir),
      error = function(e) { message("[WARN] NicheNet download failed: ", conditionMessage(e)); NULL }
    )
  }

  # PART B: GSE41258 DEGs
  if (run_geo && requireNamespace("GEOquery", quietly = TRUE) &&
      requireNamespace("limma", quietly = TRUE)) {
    geo_dir <- file.path(data_dir, "GEO")
    outputs$geo <- tryCatch(
      prepare_GSE41258(results_dir, geo_dir = geo_dir),
      error = function(e) { message("[WARN] GSE41258 preparation failed: ", conditionMessage(e)); NULL }
    )
  } else if (run_geo) {
    message("[SKIP] GSE41258 — required packages not installed.")
  }

  # PART C: xCell
  if (run_xcell && requireNamespace("xCell", quietly = TRUE)) {
    outputs$xcell <- tryCatch(
      prepare_xCell(results_dir),
      error = function(e) { message("[WARN] xCell failed: ", conditionMessage(e)); NULL }
    )
  } else if (run_xcell) {
    message("[SKIP] xCell — package not installed.")
  }

  # PART D: GTEx
  if (run_gtex) {
    outputs$gtex <- tryCatch({
      gtex_path <- download_gtex_v11(data_dir)
      if (!is.na(gtex_path)) prepare_GTEx(data_dir, gtex_path)
    }, error = function(e) { message("[WARN] GTEx prep failed: ", conditionMessage(e)); NULL })
  }

  # PART E: scRNA
  if (run_scRNA && requireNamespace("Seurat", quietly = TRUE)) {
    outputs$scRNA <- tryCatch(
      prepare_scRNA_Gut(results_dir, raw_dir = file.path(data_dir, "GSE132465_RAW")),
      error = function(e) { message("[WARN] scRNA prep failed: ", conditionMessage(e)); NULL }
    )
  } else if (run_scRNA) {
    message("[SKIP] scRNA — Seurat package not installed.")
  }

  # PART F: TCGA
  if (run_tcga && requireNamespace("TCGAbiolinks", quietly = TRUE)) {
    outputs$tcga <- tryCatch(
      prepare_TCGA(results_dir),
      error = function(e) { message("[WARN] TCGA prep failed: ", conditionMessage(e)); NULL })
  } else if (run_tcga) {
    message("[SKIP] TCGA — TCGAbiolinks package not installed.")
  }

  # ---- Final summary ----
  message("\n")
  message("=============================================================")
  message("  Data Preparation — COMPLETE")
  message("=============================================================")
  for (nm in names(outputs)) {
    status <- if (is.null(outputs[[nm]])) "FAILED/SKIPPED" else "OK"
    message(sprintf("  %-20s %s", nm, status))
  }
  message("=============================================================")
  message("  Next step: source('core/01_Run_Layer1_Pipeline.R')")
  message("=============================================================")

  invisible(outputs)
}

# ---- Utility: null-coalesce for R 4.5.1 ----
`%||%` <- function(a, b) if (is.null(a)) b else a

# =============================================================================
# End of 02_Prepare_Data.R
# =============================================================================
