# =============================================================================
# CrossMet-PMN: build_custom_TCGA_model.R — S_driver Personalization Tool
# =============================================================================
# Version:  1.0.0
# License:  MIT
# Created:  2026-05-18
#
# Builds a custom TCGA survival model_df for ANY cancer type.
# Designed for pan-cancer extension of the CrossMet-PMN framework.
#
# The bundled TCGA_ModelDF_COAD_READ.rds covers CRC (COAD+READ, 216 genes).
# For NEW cancer types (e.g., melanoma brain metastasis, lung cancer, etc.),
# use this tool to build a project-specific model_df for S_driver.
#
# ┌─────────────────────────────────────────────────────────────┐
# │  Workflow                                                     │
# │  1. User provides: gene_list + tcga_project(s)                │
# │  2. Script downloads clinical + expression via TCGAbiolinks   │
# │  3. Builds model_df: SampleID | time | status | [gene_1...N]  │
# │  4. Saves to user-specified output path                       │
# │  5. User passes path to run_CrossMet_Layer1(tcga_path=...)    │
# └─────────────────────────────────────────────────────────────┘
#
# Usage:
#   source("core/03_Build_Custom_TCGA_Model.R")
#
#   # Melanoma brain metastasis validation
#   model <- build_custom_TCGA_model(
#     gene_list     = c("MXRA5","GDF15","PDGFB","PAICS",...),
#     tcga_projects = "TCGA-SKCM",
#     output_path   = "results/tcga/model_df_SKCM.rds"
#   )
#
#   # Then in Layer 1:
#   result <- run_CrossMet_Layer1(deg_df, "output/",
#     target_organ = "Brain",
#     tcga_path    = "results/tcga/model_df_SKCM.rds")
#
# Dependencies:
#   TCGAbiolinks (≥ 2.30), SummarizedExperiment, dplyr, survival
#   Internet connection (first run — downloads from GDC)
# =============================================================================

# ---- Path Auto-Detection ----
.SCRIPT_DIR <- tryCatch(
  dirname(normalizePath(sys.frame(1)$ofile)),
  error = function(e) getwd()
)

# ---- TCGA Project Reference ----
# Maps common cancer types to their TCGA project IDs.
# Format: c("TCGA-XXXX", "TCGA-YYYY") — multiple projects can be merged.
TCGA_PROJECTS <- list(
  # Gastrointestinal
  CRC    = c("TCGA-COAD", "TCGA-READ"),   # Colorectal adenocarcinoma
  COAD   = "TCGA-COAD",
  READ   = "TCGA-READ",
  STAD   = "TCGA-STAD",                    # Stomach adenocarcinoma
  ESCA   = "TCGA-ESCA",                    # Esophageal carcinoma
  LIHC   = "TCGA-LIHC",                    # Liver hepatocellular carcinoma
  PAAD   = "TCGA-PAAD",                    # Pancreatic adenocarcinoma

  # Respiratory
  LUAD   = "TCGA-LUAD",                    # Lung adenocarcinoma
  LUSC   = "TCGA-LUSC",                    # Lung squamous cell carcinoma
  Lung   = c("TCGA-LUAD", "TCGA-LUSC"),    # Combined lung

  # Skin
  SKCM   = "TCGA-SKCM",                    # Skin cutaneous melanoma
  Melanoma = "TCGA-SKCM",

  # Brain
  GBM    = "TCGA-GBM",                     # Glioblastoma multiforme
  LGG    = "TCGA-LGG",                     # Brain lower grade glioma
  Brain  = c("TCGA-GBM", "TCGA-LGG"),      # Combined brain

  # Breast
  BRCA   = "TCGA-BRCA",

  # Urogenital
  PRAD   = "TCGA-PRAD",                    # Prostate adenocarcinoma
  KIRC   = "TCGA-KIRC",                    # Kidney renal clear cell carcinoma
  BLCA   = "TCGA-BLCA",                    # Bladder urothelial carcinoma

  # Head & Neck
  HNSC   = "TCGA-HNSC",                    # Head and neck squamous cell

  # Gynecological
  OV     = "TCGA-OV",                      # Ovarian serous cystadenocarcinoma
  UCEC   = "TCGA-UCEC",                    # Uterine corpus endometrial
  CESC   = "TCGA-CESC",                    # Cervical squamous cell

  # Hematologic
  LAML   = "TCGA-LAML",                    # Acute myeloid leukemia
  DLBC   = "TCGA-DLBC",                    # Diffuse large B-cell lymphoma

  # Other
  THCA   = "TCGA-THCA",                    # Thyroid carcinoma
  SARC   = "TCGA-SARC"                     # Sarcoma
)

#' Build a Custom TCGA Survival Model DataFrame
#'
#' @description
#' Downloads clinical survival data and gene expression (TPM) from
#' TCGA for user-specified project(s) and genes. Builds a model_df
#' compatible with the CrossMet-PMN S_driver module.
#'
#' The function is IDEMPOTENT: if `output_path` already exists, it
#' loads and returns the cached result.
#'
#' @param gene_list Character vector. HUGO gene symbols to extract
#'   expression for. Pass your DEG list here.
#' @param tcga_projects Character vector. One or more TCGA project IDs.
#'   Use shorthand names from the built-in `TCGA_PROJECTS` reference
#'   (e.g., `"CRC"`, `"SKCM"`, `"Lung"`, `"Brain"`) or raw project IDs
#'   (e.g., `"TCGA-SKCM"`, `c("TCGA-COAD","TCGA-READ")`).
#' @param output_path Character. File path for the output .rds file.
#'   Default: `"results/tcga/model_df_custom.rds"`.
#' @param data_dir Character. Directory for GDCdata cache. GDCprepare
#'   caches downloaded files here. Default: `"GDCdata"`.
#' @param verbose Logical. Print progress messages.
#'
#' @return A data.frame with columns:
#'   - SampleID: TCGA submitter_id
#'   - time: Overall survival (months)
#'   - status: 0 = alive, 1 = dead
#'   - [gene_1]...[gene_N]: TPM expression (NA → median imputed)
#'
#' @section S_driver Integration:
#' Pass the output path to `run_CrossMet_Layer1()`:
#' ```
#' result <- run_CrossMet_Layer1(deg_df, "output/",
#'   target_organ = "Brain",
#'   tcga_path    = "results/tcga/model_df_SKCM.rds")
#' ```
#'
#' @section Important Notes:
#' - First run downloads ~2-4 GB of data per project. Use a stable internet connection.
#' - GDCprepare caches data in `data_dir`. Subsequent runs are fast.
#' - Clinical data requires `days_to_death` and `days_to_last_follow_up` fields.
#'   Projects without complete OS data will have fewer analyzable samples.
#' - Genes not found in TCGA STAR-Counts (GENCODE v36 annotation) are silently
#'   excluded. S_driver assigns them KM_Logrank_P = 1.0 (no penalty).
#'
#' @examples
#' \dontrun{
#' # Melanoma brain metastasis
#' genes <- c("MXRA5","GDF15","PDGFB","PAICS","AHCY","HMGB3","WDR12")
#' model <- build_custom_TCGA_model(
#'   gene_list     = genes,
#'   tcga_projects = "SKCM",
#'   output_path   = "results/tcga/model_df_SKCM.rds"
#' )
#'
#' # Combine lung adenocarcinoma + squamous
#' model <- build_custom_TCGA_model(
#'   gene_list     = my_lung_genes,
#'   tcga_projects = c("TCGA-LUAD", "TCGA-LUSC"),
#'   output_path   = "results/tcga/model_df_Lung.rds"
#' )
#' }
#'
#' @export
build_custom_TCGA_model <- function(
    gene_list,
    tcga_projects,
    output_path = "results/tcga/model_df_custom.rds",
    data_dir    = "GDCdata",
    verbose     = TRUE) {

  # ---- Argument validation ----
  if (missing(gene_list) || length(gene_list) == 0) {
    stop("[ERROR] gene_list is required and must contain at least one gene symbol.")
  }
  if (missing(tcga_projects) || length(tcga_projects) == 0) {
    stop("[ERROR] tcga_projects is required. Use shorthand (e.g., 'SKCM') or full ID (e.g., 'TCGA-SKCM').")
  }

  # Resolve shorthand project names
  tcga_projects <- .resolve_projects(tcga_projects)

  # ---- Idempotency check ----
  if (file.exists(output_path)) {
    if (verbose) message(sprintf("[SKIP] Model already exists: %s", output_path))
    if (verbose) message("  Delete the file first if you want to rebuild it.")
    return(invisible(readRDS(output_path)))
  }

  # ---- Package check ----
  if (verbose) message("[INFO] Checking required packages...")
  .check_tcga_packages()

  suppressPackageStartupMessages({
    library(TCGAbiolinks)
    library(SummarizedExperiment)
    library(dplyr)
  })

  # ---- Step 1: Clinical survival data ----
  if (verbose) {
    message("\n=============================================================")
    message(sprintf("  Step 1/4: Clinical survival data (%d projects)", length(tcga_projects)))
    message("=============================================================")
  }

  clinical_list <- list()
  for (proj in tcga_projects) {
    if (verbose) message(sprintf("  Querying %s ...", proj))
    tryCatch({
      clin <- GDCquery_clinic(proj, type = "clinical")
      clinical_list[[proj]] <- clin
      if (verbose) message(sprintf("    %d patients", nrow(clin)))
    }, error = function(e) {
      message(sprintf("    [WARN] Failed to query %s: %s", proj, conditionMessage(e)))
    })
  }

  if (length(clinical_list) == 0) {
    stop("[ERROR] Failed to download clinical data for all specified projects.")
  }

  tcga_clinical <- dplyr::bind_rows(clinical_list)

  tcga_surv <- tcga_clinical %>%
    dplyr::select(
      dplyr::any_of(c("submitter_id", "days_to_last_follow_up",
                       "days_to_death", "vital_status"))
    ) %>%
    dplyr::mutate(
      time   = ifelse(
        !is.na(.data$days_to_death),
        .data$days_to_death,
        .data$days_to_last_follow_up
      ) / 30.44,
      status = ifelse(.data$vital_status == "Dead", 1, 0)
    ) %>%
    dplyr::filter(!is.na(.data$time) & .data$time > 0 & !is.na(.data$status)) %>%
    dplyr::rename(SampleID = .data$submitter_id)

  if (verbose) {
    n_events <- sum(tcga_surv$status == 1)
    message(sprintf(
      "\n  Total: %d patients with complete OS (%d events, %.1f%%)",
      nrow(tcga_surv), n_events, n_events / nrow(tcga_surv) * 100
    ))
  }

  if (nrow(tcga_surv) < 10) {
    stop(sprintf(
      "[ERROR] Only %d patients with complete OS data. Need at least 10 for meaningful survival analysis.",
      nrow(tcga_surv)
    ))
  }

  # ---- Step 2: Expression data ----
  if (verbose) {
    message("\n=============================================================")
    message(sprintf("  Step 2/4: Gene expression (%d genes, %d projects)",
                    length(gene_list), length(tcga_projects)))
    message("=============================================================")
    message("  This step downloads ~2-4 GB per project on first run.")
    message("  Subsequent runs use cached GDCdata — much faster.\n")
  }

  # Ensure clean gene symbols
  gene_list <- toupper(unique(gene_list[!is.na(gene_list) & gene_list != ""]))

  query <- GDCquery(
    project       = tcga_projects,
    data.category = "Transcriptome Profiling",
    data.type     = "Gene Expression Quantification",
    workflow.type = "STAR - Counts"
  )

  if (verbose) message("  Downloading expression data (GDCdownload)...")
  GDCdownload(query, method = "api", files.per.chunk = 50,
              directory = data_dir)

  if (verbose) message("  Preparing expression matrix (GDCprepare)...")
  if (verbose) message("  (This may take 5-15 minutes depending on project size)")

  tcga_data <- GDCprepare(query, directory = data_dir)
  expr_mat  <- SummarizedExperiment::assay(tcga_data, "tpm_unstrand")
  row_data  <- SummarizedExperiment::rowData(tcga_data)
  gene_names <- toupper(as.character(row_data$gene_name))
  valid_genes <- !is.na(gene_names) & nzchar(gene_names)
  expr_mat <- expr_mat[valid_genes, , drop = FALSE]
  rownames(expr_mat) <- gene_names[valid_genes]

  # TCGA/Gencode annotations can contain duplicated symbols. Keep the
  # representative row with the highest mean TPM for deterministic extraction.
  if (any(duplicated(rownames(expr_mat)))) {
    gene_mean <- rowMeans(expr_mat, na.rm = TRUE)
    expr_mat <- expr_mat[order(gene_mean, decreasing = TRUE), , drop = FALSE]
    expr_mat <- expr_mat[!duplicated(rownames(expr_mat)), , drop = FALSE]
  }

  if (verbose) {
    message(sprintf("  Expression matrix: %d genes x %d samples",
                    nrow(expr_mat), ncol(expr_mat)))
  }

  # ---- Step 3: Extract target genes ----
  if (verbose) {
    message("\n=============================================================")
    message("  Step 3/4: Extracting target genes")
    message("=============================================================")
  }

  genes_found  <- intersect(gene_list, rownames(expr_mat))
  genes_missing <- setdiff(gene_list, rownames(expr_mat))

  if (verbose) {
    message(sprintf("  Requested: %d genes", length(gene_list)))
    message(sprintf("  Found:     %d genes (%.0f%%)",
                    length(genes_found),
                    length(genes_found) / length(gene_list) * 100))
  }

  if (length(genes_missing) > 0) {
    if (verbose) {
      message(sprintf("  Missing:   %d genes", length(genes_missing)))
      message(sprintf("  %s", paste(head(genes_missing, 20), collapse = ", ")))
    }
    if (length(genes_missing) > 20 && verbose) {
      message(sprintf("  ... and %d more", length(genes_missing) - 20))
    }
  }

  if (length(genes_found) == 0) {
    stop("[ERROR] None of the requested genes were found in TCGA expression data.\n",
         "  Check that gene symbols are valid HUGO names.\n",
         "  TCGA STAR-Counts uses GENCODE v36 annotation.")
  }

  expr_target <- expr_mat[genes_found, , drop = FALSE]
  colnames(expr_target) <- substr(colnames(expr_target), 1, 12)
  expr_target <- expr_target[, !duplicated(colnames(expr_target)), drop = FALSE]

  # ---- Step 4: Build model_df ----
  if (verbose) {
    message("\n=============================================================")
    message("  Step 4/4: Building model_df")
    message("=============================================================")
  }

  common_samples <- intersect(colnames(expr_target), tcga_surv$SampleID)

  if (verbose) {
    message(sprintf("  Expression samples: %d", ncol(expr_target)))
    message(sprintf("  Survival samples:   %d", nrow(tcga_surv)))
    message(sprintf("  Matched samples:    %d", length(common_samples)))
  }

  if (length(common_samples) < 10) {
    stop(sprintf(
      "[ERROR] Only %d matched samples. Need at least 10.",
      length(common_samples)
    ))
  }

  expr_final <- t(expr_target[, common_samples, drop = FALSE])
  surv_final <- tcga_surv %>%
    dplyr::filter(.data$SampleID %in% common_samples) %>%
    dplyr::arrange(match(.data$SampleID, rownames(expr_final)))

  model_df <- data.frame(
    SampleID = surv_final$SampleID,
    time     = surv_final$time,
    status   = surv_final$status,
    stringsAsFactors = FALSE
  )

  for (gn in genes_found) {
    vals <- as.numeric(expr_final[, gn])
    nas  <- is.na(vals)
    if (any(nas)) {
      med_val <- stats::median(vals, na.rm = TRUE)
      vals[nas] <- if (is.na(med_val)) 0 else med_val
    }
    model_df[[gn]] <- vals
  }

  # ---- Save ----
  dir.create(dirname(output_path), showWarnings = FALSE, recursive = TRUE)
  saveRDS(model_df, output_path)

  if (verbose) {
    n_events <- sum(model_df$status == 1)
    message(sprintf("\n  Final model_df: %d samples x %d columns",
                    nrow(model_df), ncol(model_df)))
    message(sprintf("  Events (death): %d / %d (%.1f%%)",
                    n_events, nrow(model_df),
                    n_events / nrow(model_df) * 100))
    message(sprintf("  Gene coverage:  %d / %d (%.0f%%)",
                    length(genes_found), length(gene_list),
                    length(genes_found) / length(gene_list) * 100))
    message(sprintf("\n[OK] Saved: %s", normalizePath(output_path)))
    message("\n=============================================================")
    message("  Next: pass tcga_path to run_CrossMet_Layer1()")
    message("=============================================================")
  }

  invisible(model_df)
}

# ============================================================================
# Internal Helpers
# ============================================================================

# Resolve shorthand project names to full TCGA IDs
.resolve_projects <- function(projects) {
  resolved <- character(0)
  for (p in projects) {
    if (p %in% names(TCGA_PROJECTS)) {
      resolved <- c(resolved, TCGA_PROJECTS[[p]])
    } else if (grepl("^TCGA-", p)) {
      resolved <- c(resolved, p)
    } else {
      # Try case-insensitive match
      matches <- TCGA_PROJECTS[grepl(p, names(TCGA_PROJECTS), ignore.case = TRUE)]
      if (length(matches) > 0) {
        resolved <- c(resolved, unlist(matches, use.names = FALSE))
      } else {
        warning(sprintf(
          "Unknown project '%s'. Expected TCGA-XXXX or shorthand like %s.",
          p, paste(head(names(TCGA_PROJECTS), 8), collapse = ", ")
        ))
      }
    }
  }
  if (length(resolved) == 0) stop("[ERROR] No valid TCGA projects resolved.")
  unique(resolved)
}

# Check required packages
.check_tcga_packages <- function() {
  required <- c("TCGAbiolinks", "SummarizedExperiment", "dplyr")
  installed <- rownames(utils::installed.packages())
  missing <- setdiff(required, installed)

  if (length(missing) > 0) {
    msg <- paste0(
      "[ERROR] Missing required packages: ", paste(missing, collapse = ", "), "\n\n",
      "Install with:\n",
      "  if (!require('BiocManager')) install.packages('BiocManager')\n",
      "  BiocManager::install(c('", paste(missing, collapse = "','"), "'))\n"
    )
    stop(msg)
  }
  invisible(TRUE)
}

#' List Available TCGA Projects
#'
#' Prints the built-in project reference table with shorthand names
#' and their corresponding TCGA project IDs.
#'
#' @return Invisibly returns the TCGA_PROJECTS list.
#' @export
list_tcga_projects <- function() {
  cat("\nAvailable TCGA project shorthands:\n")
  cat(sprintf("  %-15s %s\n", "Shorthand", "TCGA Project(s)"))
  cat(sprintf("  %-15s %s\n", "---------", "----------------"))
  for (nm in sort(names(TCGA_PROJECTS))) {
    projs <- TCGA_PROJECTS[[nm]]
    cat(sprintf("  %-15s %s\n", nm, paste(projs, collapse = " + ")))
  }
  cat(sprintf("\n  Use shorthand: build_custom_TCGA_model(gene_list, tcga_projects = '%s')\n",
              names(TCGA_PROJECTS)[1]))
  cat("  Or raw IDs:    build_custom_TCGA_model(gene_list, tcga_projects = c('TCGA-XXXX', 'TCGA-YYYY'))\n\n")
  invisible(TCGA_PROJECTS)
}

# =============================================================================
# End of build_custom_TCGA_model.R
# =============================================================================
