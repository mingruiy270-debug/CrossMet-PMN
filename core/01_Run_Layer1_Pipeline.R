# =============================================================================
# CrossMet-PMN: Layer 1 Pipeline — Full-Pool RRA + Paracrine Gate
# =============================================================================
# Version:  1.0.0 (open-source release)
# License:  MIT
# Author:   CrossMet-PMN Consortium
# Created:  2026-05-18
#
# Architecture:
#   PHASE 1 — Full-Pool Scoring (8 modules x N genes)
#     ALL N input genes are scored through 8 orthogonal biological dimensions
#     → Robust Rank Aggregation (RRA) with maximal statistical power
#   PHASE 2 — Paracrine Gate (organ-blind biological filter)
#     Post-hoc audit against unified reference DB (CellChatDB + NicheNet LR +
#     HPA Secretome → 2,365 genes). Applied AFTER RRA to prevent P-hacking.
#
# Input:
#   A data.frame with columns: Gene (HUGO symbol), logFC (numeric),
#   adj.P.Val (numeric FDR). One row per gene.
#
# Output (written to `output_dir`):
#   - FullPool_RRA_Ranking.csv   All genes, full 8-module scores + RRA ranking
#   - ParacrineGate_Final.csv    Full score matrix with gate audit columns
#   - FullPool_RRA_Ranking.rds   RDS copies for downstream R consumers
#   - ParacrineGate_Final.rds
#
# Dependencies (R packages):
#   RobustRankAggreg (≥ 1.2), CellChat (≥ 1.6), dplyr, survival, ggplot2
#
# External data (optional — modules skipped gracefully when absent):
#   data/Paracrine_Reference_DB.rds  Paracrine knowledge base (REQUIRED)
#   data/lr_network_human_21122021.rds  NicheNet LR cache (recommended)
#   GTEx gene median TPM .gct.gz          S_source, S_blood, S_receptor
#   scRNA Seurat .rds (gut)               S_cell
#   xCell scores + expression matrix      S_tme
#   TCGA survival model_df.rds            S_driver
#
# Usage:
#   library(CellChat)                        # loads CellChatDB.human
#   setwd("CrossMet-PMN/")                   # project root (any directory works)
#   source("core/01_Run_Layer1_Pipeline.R")
#
#   deg <- read.csv("my_degs.csv", stringsAsFactors = FALSE)
#   result <- run_CrossMet_Layer1(
#     deg_dataframe = deg,
#     output_dir    = "results/lung_layer1/",
#     target_organ  = "Lung"
#   )
# =============================================================================

# ---- Path Auto-Detection ----
# Captured at source() time — works regardless of user's getwd().
.SCRIPT_DIR <- tryCatch(
  dirname(normalizePath(sys.frame(1)$ofile)),
  error = function(e) getwd()
)
.PROJECT_ROOT <- normalizePath(file.path(.SCRIPT_DIR, ".."), mustWork = FALSE)

# Bundled data files (shipped inside core/data/)
.BUNDLED_DB_PATH    <- file.path(.SCRIPT_DIR, "data", "Paracrine_Reference_DB.rds")
.BUNDLED_NN_PATH    <- file.path(.SCRIPT_DIR, "data", "lr_network_human_21122021.rds")
.BUNDLED_GTEX_PATH  <- file.path(.SCRIPT_DIR, "data", "GTEx_Builtin_OrganExpr.rds")
.BUNDLED_TCGA_PATH  <- file.path(.SCRIPT_DIR, "data", "TCGA_ModelDF_COAD_READ.rds")

# Auto-discover prepared data files.
# Returns the path if the file exists, otherwise NULL (module degrades gracefully).
# This enables one-click workflow: run 02_Prepare_Data.R → all paths auto-discovered.
.auto_path <- function(relative_path) {
  if (is.null(relative_path) || length(relative_path) == 0 || is.na(relative_path)) {
    return(NULL)
  }
  is_abs <- grepl("^(?:[A-Za-z]:[/\\\\]|/|\\\\\\\\)", relative_path)
  candidates <- if (is_abs) {
    relative_path
  } else {
    c(
      relative_path,
      file.path(getwd(), relative_path),
      file.path(.PROJECT_ROOT, relative_path),
      file.path(.SCRIPT_DIR, relative_path)
    )
  }
  candidates <- unique(normalizePath(candidates, mustWork = FALSE))
  hit <- candidates[file.exists(candidates)]
  if (length(hit) > 0) return(hit[1])
  NULL
}

# #############################################################################
#                                                                             #
#   PACKAGE DEPENDENCY CHECK                                                  #
#                                                                             #
# #############################################################################

.check_packages <- function(stop_on_missing = TRUE) {
  required <- c(
    "RobustRankAggreg", "CellChat", "dplyr", "tidyr",
    "ggplot2", "survival"
  )
  optional <- c(
    "Seurat"          # only if scRNA data provided
  )

  installed <- rownames(utils::installed.packages())
  missing_req <- setdiff(required, installed)

  if (length(missing_req) > 0) {
    msg <- paste0(
      "[ERROR] Missing required packages: ", paste(missing_req, collapse = ", "), "\n",
      "  Install CRAN packages with install.packages().\n",
      "  Install CellChat from its current upstream distribution (Bioconductor/GitHub as applicable).\n"
    )
    if (stop_on_missing) stop(msg) else message(msg)
  }

  missing_opt <- setdiff(optional, installed)
  if (length(missing_opt) > 0) {
    message(sprintf("[INFO] Optional packages not installed: %s",
                    paste(missing_opt, collapse = ", ")))
  }

  invisible(missing_req)
}

# #############################################################################
#                                                                             #
#   UTILITY FUNCTIONS                                                         #
#                                                                             #
# #############################################################################

# Inverse-normal rank transformation
# Converts numeric vector to Z-scores via rank-based inverse normal.
# Ties receive average rank; NAs are kept in place.
# Returns: numeric vector of Z-scores (same length as input).
rankZ <- function(x) {
  n <- sum(!is.na(x))
  if (n <= 1) return(rep(NA_real_, length(x)))
  r <- rank(x, na.last = "keep", ties.method = "average")
  stats::qnorm((r - 0.5) / n)
}

# Min-max normalization to [0, 1]
# Maps values linearly so min → 0, max → 1.
# If all values are identical, returns 0.5 for all entries.
normalize_01 <- function(x) {
  rng <- range(x, na.rm = TRUE)
  if (rng[1] == rng[2]) return(rep(0.5, length(x)))
  (x - rng[1]) / (rng[2] - rng[1])
}

.GTEX_ORGAN_ALIASES <- c(
  "Lung" = "Lung",
  "Liver" = "Liver",
  "Colon" = "Colon",
  "Colon_Transverse" = "Colon",
  "Stomach" = "Stomach",
  "Heart" = "Heart",
  "Heart_Left_Ventricle" = "Heart",
  "Kidney" = "Kidney",
  "Kidney_Cortex" = "Kidney",
  "Pancreas" = "Pancreas",
  "Spleen" = "Spleen",
  "Whole_Blood" = "Whole_Blood",
  "Blood" = "Whole_Blood",
  "Brain" = "Brain",
  "Brain_Cortex" = "Brain",
  "Prostate" = "Prostate",
  "Thyroid" = "Thyroid",
  "Adrenal" = "Adrenal",
  "Adrenal_Gland" = "Adrenal",
  "Skin" = "Skin",
  "Skin_Sun_Exposed_Lower_leg" = "Skin",
  "Breast" = "Breast",
  "Breast_Mammary_Tissue" = "Breast"
)

.resolve_gtex_organ <- function(gtex, organ, context = "organ") {
  if (is.null(organ) || length(organ) == 0 || is.na(organ[1]) || !nzchar(organ[1])) {
    stop(sprintf("[ERROR] %s is required.", context))
  }
  organ <- organ[1]
  cols <- setdiff(colnames(gtex), "Symbol")
  if (organ %in% cols) return(organ)

  alias <- unname(.GTEX_ORGAN_ALIASES[organ])
  if (!is.na(alias) && alias %in% cols) return(alias)
  reverse_alias <- names(.GTEX_ORGAN_ALIASES)[
    .GTEX_ORGAN_ALIASES %in% c(organ, alias)
  ]
  reverse_hit <- intersect(reverse_alias, cols)
  if (length(reverse_hit) > 0) return(reverse_hit[1])

  normalize_name <- function(x) tolower(gsub("[^A-Za-z0-9]", "", x))
  exact_norm <- cols[normalize_name(cols) == normalize_name(organ)]
  if (length(exact_norm) > 0) return(exact_norm[1])

  alias_norm <- if (!is.na(alias)) cols[normalize_name(cols) == normalize_name(alias)] else character(0)
  if (length(alias_norm) > 0) return(alias_norm[1])

  stop(sprintf(
    "[ERROR] %s '%s' not found in GTEx columns. Available columns: %s",
    context, organ, paste(cols, collapse = ", ")
  ))
}

# Safe NA/Inf replacement within a vector
# Replaces NA, NaN, Inf with the minimum finite value.
.clamp_na_inf <- function(v) {
  finite_vals <- v[is.finite(v)]
  if (length(finite_vals) == 0) return(rep(0, length(v)))
  min_val <- min(finite_vals, na.rm = TRUE)
  v[is.na(v) | !is.finite(v)] <- min_val
  v
}

# ---------------------------------------------------------------------------
# Paracrine Gate (organ-blind biological filter)
#
# Gate criterion: a gene passes if it appears in ANY of the three sources
#   (1) CellChatDB.human ligand database
#   (2) NicheNet ligand-receptor network
#   (3) Human Protein Atlas secretome (SignalP-verified)
#
# This function is ORGAN-BLIND — zero lung/liver-specific logic.
# ---------------------------------------------------------------------------

Paracrine_Gate <- function(candidate_genes, reference_db_path) {
  if (!file.exists(reference_db_path)) {
    stop(sprintf(
      "[ERROR] Paracrine Reference DB not found: %s\n",
      reference_db_path
    ))
  }

  kb       <- readRDS(reference_db_path)
  ref_pool <- kb$Reference_Secretome_LR_Pool
  src_df   <- kb$Source

  result <- data.frame(
    Gene        = candidate_genes,
    Gate_Pass   = candidate_genes %in% ref_pool,
    Gate_Reason = ifelse(
      candidate_genes %in% ref_pool,
      "PASS — Secreted ligand (CellChatDB / NicheNet LR / HPA Secretome)",
      "ELIMINATED — Not in reference secretome/LR pool"
    ),
    Gate_Source = NA_character_,
    stringsAsFactors = FALSE
  )

  for (i in seq_len(nrow(result))) {
    if (result$Gate_Pass[i]) {
      idx <- which(src_df$Gene == result$Gene[i])
      if (length(idx) > 0) result$Gate_Source[i] <- src_df$Source[idx[1]]
    }
  }

  result
}

apply_paracrine_gate <- function(score_matrix, reference_db_path) {
  if (!"Layer1_RRA_score" %in% colnames(score_matrix)) {
    stop("[ERROR] score_matrix must contain 'Layer1_RRA_score' column. Run RRA first.")
  }

  gate_result <- Paracrine_Gate(score_matrix$Gene, reference_db_path)

  score_matrix$Gate_Pass      <- gate_result$Gate_Pass
  score_matrix$Gate_Reason    <- gate_result$Gate_Reason
  score_matrix$Gate_Source    <- gate_result$Gate_Source
  score_matrix$RRA_Significant <- score_matrix$Layer1_RRA_score < 0.05

  score_matrix$ParacrineGate_Outcome <- with(score_matrix, ifelse(
    Gate_Pass,
    paste0("PASS (", Gate_Source, ")"),
    Gate_Reason
  ))

  score_matrix
}

# #############################################################################
#                                                                             #
#   MODULE: LR MINING (CellChatDB + NicheNet)                                 #
#                                                                             #
# #############################################################################

# Resolve CellChatDB receptor complexes to individual gene symbols.
# Handles both direct gene symbols and multi-subunit complexes.
.resolve_receptors <- function(receptor_field, complex_db, gene_info) {
  # Single complex entry (e.g., "TGFBR1_TGFBR2")
  if (receptor_field %in% rownames(complex_db)) {
    row <- complex_db[receptor_field, ]
    subunits <- unique(as.character(unlist(row)))
    subunits <- subunits[subunits != "" & !is.na(subunits)]
    subunits <- toupper(subunits)
    return(intersect(subunits, gene_info$Symbol))
  }

  parts <- unlist(strsplit(receptor_field, "_"))
  resolved <- character(0)
  for (p in parts) {
    if (p %in% rownames(complex_db)) {
      row <- complex_db[p, ]
      subs <- unique(as.character(unlist(row)))
      subs <- subs[subs != "" & !is.na(subs)]
      resolved <- c(resolved, toupper(subs))
    } else if (toupper(p) %in% gene_info$Symbol) {
      resolved <- c(resolved, toupper(p))
    }
  }
  unique(intersect(resolved, gene_info$Symbol))
}

# Mine ligand-receptor pairs from CellChatDB and NicheNet.
# Returns a list with: lr_pairs (data.frame), receptor_map (list),
# n_cellchat (int), n_nichenet (int), nichenet_loaded (bool).
.mine_ligand_receptors <- function(gene_list, nichenet_lr_path = NULL) {
  CellChatDB <- CellChatDB.human
  lr_db      <- CellChatDB$interaction
  complex_db <- CellChatDB$complex
  gene_info  <- CellChatDB$geneInfo

  # --- CellChatDB ---
  lr_cellchat <- lr_db %>%
    dplyr::filter(ligand %in% gene_list) %>%
    dplyr::select(interaction_name, pathway_name, ligand, receptor,
                  annotation, evidence) %>%
    dplyr::mutate(source_db = "CellChatDB")

  n_cellchat <- nrow(lr_cellchat)
  message(sprintf("  CellChatDB L-R pairs: %d", n_cellchat))

  lr_receptor_map <- list()
  for (i in seq_len(nrow(lr_cellchat))) {
    lig <- lr_cellchat$ligand[i]
    rec <- lr_cellchat$receptor[i]
    genes <- .resolve_receptors(rec, complex_db, gene_info)
    if (length(genes) > 0) {
      if (is.null(lr_receptor_map[[lig]])) {
        lr_receptor_map[[lig]] <- genes
      } else {
        lr_receptor_map[[lig]] <- unique(c(lr_receptor_map[[lig]], genes))
      }
    }
  }

  lr_pairs_all <- lr_cellchat
  lr_nichenet  <- NULL
  n_nichenet   <- 0L
  nichenet_ok  <- FALSE

  # --- NicheNet (optional) ---
  if (!is.null(nichenet_lr_path) && file.exists(nichenet_lr_path)) {
    message(sprintf("  Loading NicheNet LR from: %s", nichenet_lr_path))
    lr_nn <- readRDS(nichenet_lr_path)
    lr_nichenet <- lr_nn %>%
      dplyr::filter(from %in% gene_list) %>%
      dplyr::rename(ligand = from, receptor = to) %>%
      dplyr::mutate(source_db = "NicheNet")

    n_nichenet <- nrow(lr_nichenet)
    message(sprintf("  NicheNet L-R pairs: %d", n_nichenet))

    lr_pairs_all <- dplyr::bind_rows(
      lr_cellchat,
      lr_nichenet %>%
        dplyr::mutate(interaction_name = NA_character_,
                      pathway_name = NA_character_,
                      annotation = NA_character_,
                      evidence = NA_character_)
    ) %>% dplyr::distinct(ligand, receptor, .keep_all = TRUE)

    for (i in seq_len(nrow(lr_nichenet))) {
      lig <- lr_nichenet$ligand[i]
      rec <- lr_nichenet$receptor[i]
      if (is.null(lr_receptor_map[[lig]])) {
        lr_receptor_map[[lig]] <- rec
      } else {
        lr_receptor_map[[lig]] <- unique(c(lr_receptor_map[[lig]], rec))
      }
    }
    nichenet_ok <- TRUE
  } else {
    message("  NicheNet LR cache not provided — CellChatDB only")
  }

  n_genes_with_lr <- length(unique(lr_pairs_all$ligand))
  message(sprintf("  Genes with L-R evidence: %d / %d", n_genes_with_lr,
                  length(gene_list)))

  list(
    lr_pairs       = lr_pairs_all,
    lr_cellchat    = lr_cellchat,
    lr_nichenet    = lr_nichenet,
    receptor_map   = lr_receptor_map,
    n_cellchat     = n_cellchat,
    n_nichenet     = n_nichenet,
    nichenet_loaded = nichenet_ok
  )
}

# #############################################################################
#                                                                             #
#   MODULE SCORING FUNCTIONS                                                  #
#                                                                             #
# Each module accepts a gene list + optional data paths.                      #
# Returns a data.frame(Gene, <module_score_columns>).                         #
# When external data is absent, the module contributes 0 and logs a skip.     #
# #############################################################################

# ---- S_meta: DEG statistics rankZ composite ----
# Always runs — computed directly from the input DEG dataframe.
# Returns: data.frame(Gene, logFC, FDR, S_meta)
.module_S_meta <- function(deg_df) {
  message("[MODULE] S_meta — DEG statistics rankZ composite")

  stats <- deg_df[, c("Gene", "logFC", "adj.P.Val")]
  colnames(stats)[colnames(stats) == "adj.P.Val"] <- "FDR"

  stats$nlog10FDR <- -log10(stats$FDR + 1e-300)
  stats$rankZ_logFC <- rankZ(stats$logFC)
  stats$rankZ_nFDR  <- rankZ(stats$nlog10FDR)

  # Replace NA with column minimum
  stats$rankZ_logFC <- .clamp_na_inf(stats$rankZ_logFC)
  stats$rankZ_nFDR  <- .clamp_na_inf(stats$rankZ_nFDR)

  stats$S_meta <- stats$rankZ_logFC + stats$rankZ_nFDR

  message(sprintf("  Computed S_meta for %d genes", nrow(stats)))
  stats[, c("Gene", "logFC", "FDR", "S_meta")]
}

# ---- S_sec: Secretome + L-R evidence composite ----
# Requires: CellChatDB (always), Paracrine Reference DB, NicheNet LR (optional),
#           NicheNet ligand-target matrix (optional)
# Returns: data.frame(Gene, S_sec, N_LR_cellchat, N_LR_nichenet, ...)
.module_S_sec <- function(gene_list, lr_data, reference_db_path,
                          nichenet_lt_path = NULL) {
  message("[MODULE] S_sec — Secretome + Ligand-Receptor evidence")

  kb <- readRDS(reference_db_path)
  ref_pool <- kb$Reference_Secretome_LR_Pool

  N_GENES <- length(gene_list)

  # Secretion status from Paracrine Reference DB
  in_ref_pool   <- gene_list %in% ref_pool
  has_lr        <- gene_list %in% unique(lr_data$lr_pairs$ligand)

  # Intracellular = not in reference pool AND no L-R evidence
  is_intracellular <- !in_ref_pool & !has_lr

  S_sec_df <- data.frame(
    Gene              = gene_list,
    In_Reference_Pool = in_ref_pool,
    Has_LR_Evidence   = has_lr,
    Is_Intracellular  = is_intracellular,
    N_LR_cellchat     = sapply(gene_list, function(g) sum(lr_data$lr_cellchat$ligand == g)),
    N_LR_nichenet     = if (lr_data$nichenet_loaded) {
                          sapply(gene_list, function(g) sum(lr_data$lr_nichenet$ligand == g))
                        } else rep(0L, N_GENES),
    stringsAsFactors  = FALSE
  )

  S_sec_df <- S_sec_df %>%
    dplyr::mutate(
      Dual_DB_bonus = ifelse(N_LR_cellchat > 0 & N_LR_nichenet > 0, 1, 0),
      S_sec_annotation = as.numeric(In_Reference_Pool) * 2 +
                         as.numeric(Is_Intracellular) * (-2)
    )

  # NicheNet ligand activity (optional)
  if (!is.null(nichenet_lt_path) && file.exists(nichenet_lt_path)) {
    message("  Computing NicheNet ligand activity...")
    lt_matrix <- readRDS(nichenet_lt_path)
    pmn_targets <- c("PDGFA", "PDGFB", "TNF", "FGF1", "FGF7", "TGFB3",
                     "CXCL1", "IL4", "IL18", "VEGFA", "MMP9", "BMP2", "BMP4")
    valid_tg <- intersect(pmn_targets, colnames(lt_matrix))
    genes_in_lt <- intersect(gene_list, rownames(lt_matrix))
    act_vec <- setNames(rep(NA_real_, N_GENES), gene_list)
    if (length(genes_in_lt) > 0 && length(valid_tg) > 0) {
      lt_sub <- lt_matrix[genes_in_lt, valid_tg, drop = FALSE]
      act_vec[genes_in_lt] <- rowMeans(lt_sub, na.rm = TRUE)
    }
    S_sec_df$NicheNet_Activity <- act_vec
    S_sec_df$NicheNet_scaled   <- normalize_01(act_vec) * 4
  } else {
    S_sec_df$NicheNet_Activity <- 0
    S_sec_df$NicheNet_scaled   <- 0
  }

  S_sec_df$NicheNet_Activity[is.na(S_sec_df$NicheNet_Activity)] <- 0
  S_sec_df$NicheNet_scaled[is.na(S_sec_df$NicheNet_scaled)]     <- 0

  S_sec_df <- S_sec_df %>%
    dplyr::mutate(
      n_unique_receptors = N_LR_cellchat + N_LR_nichenet,
      LR_receptor_score  = pmin(n_unique_receptors, 4),
      S_sec_LR = NicheNet_scaled + LR_receptor_score + Dual_DB_bonus,
      S_sec    = S_sec_annotation + S_sec_LR
    )

  message(sprintf("  S_sec: %d genes with secretion evidence, %d with L-R evidence",
                  sum(in_ref_pool), sum(has_lr)))
  S_sec_df
}

# ---- Unified GTEx Data Loader ----
# Returns a data.frame(Symbol, <organ_cols>) or NULL if no GTEx data available.
# Priority: 1) full GTEx GCT file → 2) built-in reference (2,366 genes).
.load_gtex <- function(gtex_path = NULL) {
  if (!is.null(gtex_path) && file.exists(gtex_path)) {
    gtex <- read.delim(gzfile(gtex_path), skip = 2, header = TRUE, sep = "\t")
    gtex$Symbol <- gtex$Description
    # Gold-standard dedup
    num_cols <- sapply(gtex, is.numeric)
    gtex$total_expr <- rowSums(gtex[, num_cols, drop = FALSE], na.rm = TRUE)
    gtex <- gtex[order(gtex$total_expr, decreasing = TRUE), ]
    gtex <- gtex[!duplicated(gtex$Symbol), ]
    gtex <- gtex[, !colnames(gtex) %in% c("Name","Description","total_expr")]
    return(gtex)
  }
  if (file.exists(.BUNDLED_GTEX_PATH)) {
    message("  Using built-in GTEx reference (2,366 genes × 14 organs)")
    builtin <- readRDS(.BUNDLED_GTEX_PATH)
    gtex <- as.data.frame(builtin)
    gtex$Symbol <- rownames(gtex)
    rownames(gtex) <- NULL
    return(gtex)
  }
  NULL
}

# ---- S_source: Source-organ expression (GTEx source-organ TPM) ----
# Returns: data.frame(Gene, Source_Organ, Source_TPM, S_source)
.module_S_source <- function(gene_list, gtex_path = NULL,
                             source_organ = "Colon_Transverse") {
  message(sprintf("[MODULE] S_source - Source-organ expression (%s)", source_organ))

  gtex <- .load_gtex(gtex_path)
  if (is.null(gtex)) {
    message("  GTEx data not available — S_source set to 0 for all genes")
    return(data.frame(
      Gene = gene_list, Source_Organ = source_organ, Source_TPM = 0, S_source = 0,
      stringsAsFactors = FALSE
    ))
  }

  source_col <- .resolve_gtex_organ(gtex, source_organ, "source_organ")

  gtex_sub <- gtex[gtex$Symbol %in% gene_list, ]
  if (nrow(gtex_sub) == 0) {
    message("  No genes found in GTEx — S_source set to 0")
    return(data.frame(
      Gene = gene_list, Source_Organ = source_col, Source_TPM = 0, S_source = 0,
      stringsAsFactors = FALSE
    ))
  }

  gtex_sub$Source_TPM <- as.numeric(gtex_sub[[source_col]])

  df <- data.frame(Gene = gene_list, stringsAsFactors = FALSE) %>%
    dplyr::left_join(
      gtex_sub %>% dplyr::select(Symbol, Source_TPM),
      by = c("Gene" = "Symbol")
    ) %>%
    dplyr::mutate(
      Source_Organ = source_col,
      Source_TPM = ifelse(is.na(Source_TPM), 0, Source_TPM),
      S_source   = dplyr::case_when(
        Source_TPM > 50 ~ 2, Source_TPM > 10 ~ 1, TRUE ~ 0
      )
    )

  message(sprintf("  S_source: %d genes with %s TPM > 10",
                  sum(df$Source_TPM > 10), source_col))
  df
}

# ---- S_blood: Blood accessibility (GTEx whole blood + plasma evidence) ----
# Returns: data.frame(Gene, Blood_TPM, S_blood)
.module_S_blood <- function(gene_list, gtex_path = NULL, reference_db_path = NULL) {
  message("[MODULE] S_blood — Blood accessibility")

  gtex <- .load_gtex(gtex_path)
  if (is.null(gtex)) {
    message("  GTEx data not available — S_blood set to 0")
    return(data.frame(
      Gene = gene_list, Blood_TPM = 0, S_blood = 0,
      stringsAsFactors = FALSE
    ))
  }

  blood_col <- grep("Whole_Blood|Blood", colnames(gtex), value = TRUE)[1]
  if (is.na(blood_col)) blood_col <- "Whole_Blood"

  gtex_sub <- gtex[gtex$Symbol %in% gene_list, ]
  if (nrow(gtex_sub) == 0) {
    message("  No genes found in GTEx — S_blood set to 0")
    return(data.frame(
      Gene = gene_list, Blood_TPM = 0, S_blood = 0,
      stringsAsFactors = FALSE
    ))
  }

  gtex_sub$Blood_TPM <- as.numeric(gtex_sub[[blood_col]])

  # Determine if gene is secreted (from reference DB)
  is_secreted <- rep(FALSE, length(gene_list))
  if (!is.null(reference_db_path) && file.exists(reference_db_path)) {
    kb <- readRDS(reference_db_path)
    is_secreted <- gene_list %in% kb$Reference_Secretome_LR_Pool
  }

  df <- data.frame(Gene = gene_list, stringsAsFactors = FALSE) %>%
    dplyr::left_join(
      gtex_sub %>% dplyr::select(Symbol, Blood_TPM),
      by = c("Gene" = "Symbol")
    ) %>%
    dplyr::mutate(
      Blood_TPM       = ifelse(is.na(Blood_TPM), 0, Blood_TPM),
      Plasma_Proteome = is_secreted,
      Is_Secreted     = is_secreted,
      S_blood_TPM     = dplyr::case_when(
        Blood_TPM > 5 ~ 2, Blood_TPM > 1 ~ 1, TRUE ~ 0
      ),
      S_blood_plasma   = as.numeric(Plasma_Proteome) * 2,
      S_blood_secreted = as.numeric(Is_Secreted) * 1,
      S_blood = S_blood_TPM + S_blood_plasma + S_blood_secreted
    )

  message(sprintf("  S_blood: %d genes with blood TPM > 1", sum(df$Blood_TPM > 1)))
  df
}

# ---- S_receptor: Target-organ receptor tropism Z-score ----
# Requires GTEx multi-organ data + L-R receptor map.
# `target_organ` must match a GTEx column (e.g., "Lung", "Liver").
# Returns: data.frame(Gene, n_receptors, max_TropismZ, top_receptor, S_receptor)
.module_S_receptor <- function(gene_list, lr_data, gtex_path = NULL,
                               target_organ = "Lung") {
  message(sprintf("[MODULE] S_receptor — %s receptor tropism", target_organ))

  gtex <- .load_gtex(gtex_path)
  if (is.null(gtex)) {
    message("  GTEx data not available — S_receptor set to 0")
    return(data.frame(
      Gene = gene_list, n_receptors = 0L, max_TropismZ = NA_real_,
      top_receptor = NA_character_, mean_TropismZ = NA_real_,
      S_receptor = 0, stringsAsFactors = FALSE
    ))
  }

  target_col <- .resolve_gtex_organ(gtex, target_organ, "target_organ")
  avail_organs <- setdiff(colnames(gtex), "Symbol")

  if (length(avail_organs) < 2) {
    message("  Insufficient organ columns in GTEx — S_receptor set to 0")
    return(data.frame(
      Gene = gene_list, n_receptors = 0L, max_TropismZ = NA_real_,
      top_receptor = NA_character_, mean_TropismZ = NA_real_,
      S_receptor = 0, stringsAsFactors = FALSE
    ))
  }

  all_rec_genes <- unique(unlist(lr_data$receptor_map))
  all_rec_genes <- intersect(all_rec_genes, gtex$Symbol)
  message(sprintf("  %d receptor genes found in GTEx", length(all_rec_genes)))

  if (length(all_rec_genes) == 0) {
    message("  No receptor genes in GTEx — S_receptor set to 0")
    return(data.frame(
      Gene = gene_list, n_receptors = 0L, max_TropismZ = NA_real_,
      top_receptor = NA_character_, mean_TropismZ = NA_real_,
      S_receptor = 0, stringsAsFactors = FALSE
    ))
  }

  rec_expr <- gtex[gtex$Symbol %in% all_rec_genes, c("Symbol", avail_organs), drop = FALSE]
  colnames(rec_expr)[1] <- "Receptor"
  rec_expr <- rec_expr %>%
    dplyr::mutate(dplyr::across(-Receptor, as.numeric))

  if (!target_col %in% colnames(rec_expr)) {
    message(sprintf("  Target organ '%s' not in GTEx columns — S_receptor set to 0", target_organ))
    return(data.frame(
      Gene = gene_list, n_receptors = 0L, max_TropismZ = NA_real_,
      top_receptor = NA_character_, mean_TropismZ = NA_real_,
      S_receptor = 0, stringsAsFactors = FALSE
    ))
  }

  other_organs <- setdiff(colnames(rec_expr)[-1], target_col)
  if (length(other_organs) == 0) other_organs <- colnames(rec_expr)[-1]

  tropism_scores <- rec_expr %>%
    dplyr::rowwise() %>%
    dplyr::mutate(
      target_tpm = .data[[target_col]],
      other_mean = mean(dplyr::c_across(dplyr::all_of(other_organs)), na.rm = TRUE),
      other_sd   = stats::sd(dplyr::c_across(dplyr::all_of(other_organs)), na.rm = TRUE),
      TropismZ   = (target_tpm - other_mean) / max(other_sd, 0.01)
    ) %>%
    dplyr::ungroup() %>%
    dplyr::select(Receptor, TropismZ, target_tpm)

  rec_map_df <- data.frame(
    ligand   = rep(names(lr_data$receptor_map),
                   lengths(lr_data$receptor_map)),
    receptor = unlist(lr_data$receptor_map, use.names = FALSE),
    stringsAsFactors = FALSE
  )

  if (nrow(rec_map_df) > 0) {
    rec_map_df <- merge(rec_map_df, tropism_scores,
                        by.x = "receptor", by.y = "Receptor", all.x = TRUE)
    S_receptor_df <- rec_map_df %>%
      dplyr::group_by(ligand) %>%
      dplyr::summarise(
        n_receptors   = dplyr::n(),
        max_TropismZ  = max(TropismZ, na.rm = TRUE),
        top_receptor  = receptor[which.max(TropismZ)],
        mean_TropismZ = mean(TropismZ, na.rm = TRUE),
        .groups       = "drop"
      ) %>%
      dplyr::rename(Gene = ligand)
  } else {
    S_receptor_df <- data.frame(
      Gene = character(0), n_receptors = integer(0),
      max_TropismZ = numeric(0), top_receptor = character(0),
      mean_TropismZ = numeric(0)
    )
  }

  missing_rec <- setdiff(gene_list, S_receptor_df$Gene)
  if (length(missing_rec) > 0) {
    S_receptor_df <- dplyr::bind_rows(S_receptor_df, data.frame(
      Gene = missing_rec, n_receptors = 0L, max_TropismZ = NA_real_,
      top_receptor = NA_character_, mean_TropismZ = NA_real_
    ))
  }

  tropism_all <- S_receptor_df$max_TropismZ
  finite_idx <- is.finite(tropism_all)
  S_receptor_df$S_receptor <- 0
  if (sum(finite_idx) >= 2) {
    S_receptor_df$S_receptor[finite_idx] <- rankZ(tropism_all[finite_idx])
  } else if (sum(finite_idx) == 1) {
    S_receptor_df$S_receptor[finite_idx] <- 1
  }
  if (any(!finite_idx)) {
    finite_scores <- S_receptor_df$S_receptor[finite_idx]
    worst_score <- if (length(finite_scores) > 0 && any(is.finite(finite_scores))) {
      min(finite_scores, na.rm = TRUE) - 1
    } else {
      0
    }
    S_receptor_df$S_receptor[!finite_idx] <- worst_score
  }

  n_with_rec <- sum(S_receptor_df$n_receptors > 0)
  message(sprintf("  S_receptor: %d genes with >=1 receptor", n_with_rec))
  S_receptor_df
}

# ---- S_tme: Tumor microenvironment (xCell Spearman correlations) ----
# Requires: xCell scores matrix, expression matrix, metadata.
# `target_group` e.g. "CRC_Lung_Met" or "CRC_Liver_Met".
# `pmn_cell_types` — vector of TME cell type names in xCell.
# Returns: data.frame(Gene, max_abs_r, top_cell, n_sig, S_tme)
.module_S_tme <- function(gene_list, xcell_path = NULL, expr_path = NULL,
                          meta_path = NULL, target_group = "CRC_Lung_Met",
                          pmn_cell_types = NULL) {
  message("[MODULE] S_tme — TME xCell correlations")

  if (is.null(pmn_cell_types)) {
    pmn_cell_types <- c(
      "Macrophages M1", "Macrophages M2", "Macrophages",
      "mv Endothelial cells", "Endothelial cells",
      "Immature dendritic cells", "Megakaryocytes",
      "Plasma cells", "NKT"
    )
  }

  if (is.null(target_group) || length(target_group) == 0 ||
      is.na(target_group[1]) || !nzchar(target_group[1])) {
    message("  target_group not provided - S_tme set to 0")
    return(data.frame(
      Gene = gene_list, max_abs_r = 0, top_cell = NA_character_,
      n_sig = 0L, S_tme = 0, stringsAsFactors = FALSE
    ))
  }

  if (is.null(xcell_path) || !file.exists(xcell_path) ||
      is.null(expr_path) || !file.exists(expr_path) ||
      is.null(meta_path) || !file.exists(meta_path)) {
    message("  xCell/expression/metadata not available — S_tme set to 0")
    return(data.frame(
      Gene = gene_list, max_abs_r = 0, top_cell = NA_character_,
      n_sig = 0L, S_tme = 0, stringsAsFactors = FALSE
    ))
  }

  xcell_scores <- readRDS(xcell_path)
  expr_mat     <- readRDS(expr_path)
  metadata     <- readRDS(meta_path)

  target_samps <- metadata$SampleID[metadata$Group == target_group]
  if (length(target_samps) == 0) {
    message(sprintf("  No samples for group '%s' — S_tme set to 0", target_group))
    return(data.frame(
      Gene = gene_list, max_abs_r = 0, top_cell = NA_character_,
      n_sig = 0L, S_tme = 0, stringsAsFactors = FALSE
    ))
  }

  xcell_t <- xcell_scores[, target_samps, drop = FALSE]
  expr_t   <- expr_mat[, target_samps, drop = FALSE]

  .compute_cor <- function(gene, xmat, emat, cell_types) {
    if (!(gene %in% rownames(emat))) {
      return(data.frame(Gene = gene, max_abs_r = 0,
                        top_cell = NA_character_, n_sig = 0L))
    }
    ge <- as.numeric(emat[gene, ])
    results <- lapply(cell_types, function(ct) {
      if (!(ct %in% rownames(xmat))) return(c(r = NA, p = NA))
      cs <- as.numeric(xmat[ct, ])
      v <- !is.na(ge) & !is.na(cs)
      if (sum(v) < 5) return(c(r = NA, p = NA))
      tst <- stats::cor.test(ge[v], cs[v], method = "spearman", exact = FALSE)
      c(r = as.numeric(tst$estimate), p = as.numeric(tst$p.value))
    })
    rs <- sapply(results, `[`, "r")
    ps <- sapply(results, `[`, "p")
    valid <- !is.na(rs)
    if (!any(valid)) {
      return(data.frame(Gene = gene, max_abs_r = 0,
                        top_cell = NA_character_, n_sig = 0L))
    }
    best <- which.max(abs(rs[valid]))
    data.frame(
      Gene = gene, max_abs_r = max(abs(rs[valid]), na.rm = TRUE),
      top_cell = cell_types[valid][best],
      n_sig = sum(ps[valid] < 0.05, na.rm = TRUE)
    )
  }

  all_tme <- dplyr::bind_rows(lapply(gene_list, function(g) {
    .compute_cor(g, xcell_t, expr_t, pmn_cell_types)
  }))

  all_tme$S_tme_cor <- normalize_01(all_tme$max_abs_r) * 4
  all_tme$S_tme_cor[!is.finite(all_tme$S_tme_cor)] <- 0
  all_tme$S_tme <- all_tme$S_tme_cor

  message(sprintf("  S_tme computed for %d genes (%d with significant correlation)",
                  nrow(all_tme), sum(all_tme$n_sig > 0)))
  all_tme[, c("Gene", "max_abs_r", "top_cell", "n_sig", "S_tme")]
}

# ---- S_cell: Source single-cell RNA-seq expression ----
# Requires: Seurat object (.rds) with cell-type metadata.
# Returns: data.frame(Gene, Max_AvgExpr, Top_CellType, S_cell_source,
#                     n_receptors, S_cell_receptor, S_cell)
.module_S_cell <- function(gene_list, scRNA_path = NULL,
                           S_receptor_df = NULL,
                           scRNA_celltype_col = "Cell_type") {
  message("[MODULE] S_cell - Source scRNA-seq expression")

  if (is.null(scRNA_path) || !file.exists(scRNA_path)) {
    message("  scRNA data not available — S_cell set to 0")
    return(data.frame(
      Gene = gene_list, Max_AvgExpr = 0,
      Top_CellType = "Not in source scRNA", S_cell_source = 0,
      n_receptors = 0L, S_cell_receptor = 0, S_cell = 0,
      stringsAsFactors = FALSE
    ))
  }

  if (!requireNamespace("Seurat", quietly = TRUE)) {
    message("  Seurat package not installed — S_cell set to 0")
    return(data.frame(
      Gene = gene_list, Max_AvgExpr = 0,
      Top_CellType = "Seurat not installed", S_cell_source = 0,
      n_receptors = 0L, S_cell_receptor = 0, S_cell = 0,
      stringsAsFactors = FALSE
    ))
  }

  source_obj <- readRDS(scRNA_path)
  if (!scRNA_celltype_col %in% colnames(source_obj@meta.data)) {
    message(sprintf("  scRNA metadata column '%s' not found - S_cell set to 0",
                    scRNA_celltype_col))
    return(data.frame(
      Gene = gene_list, Max_AvgExpr = 0,
      Top_CellType = "Cell type metadata not found", S_cell_source = 0,
      n_receptors = 0L, S_cell_receptor = 0, S_cell = 0,
      stringsAsFactors = FALSE
    ))
  }

  genes_in_gut <- intersect(gene_list, rownames(source_obj))
  message(sprintf("  %d / %d genes found in source scRNA", length(genes_in_gut),
                  length(gene_list)))

  if (length(genes_in_gut) > 0) {
    avg <- Seurat::AverageExpression(source_obj, features = genes_in_gut,
      group.by = scRNA_celltype_col, assays = "RNA", layer = "data")
    avg_df <- as.data.frame(avg$RNA)
    avg_df$Gene <- rownames(avg_df)
    ct_cols <- setdiff(colnames(avg_df), "Gene")

    source_cell <- data.frame(
      Gene = genes_in_gut,
      Max_AvgExpr = apply(avg_df[, ct_cols, drop = FALSE], 1, max),
      Top_CellType = ct_cols[apply(avg_df[, ct_cols, drop = FALSE], 1, which.max)],
      stringsAsFactors = FALSE
    ) %>%
      dplyr::mutate(
        S_cell_source = dplyr::case_when(
          Max_AvgExpr > 1.0 ~ 2, Max_AvgExpr > 0.5 ~ 1,
          Max_AvgExpr > 0.1 ~ 0.5, TRUE ~ 0
        )
      )
  } else {
    source_cell <- data.frame(
      Gene = character(0), Max_AvgExpr = numeric(0),
      Top_CellType = character(0), S_cell_source = numeric(0)
    )
  }

  missing_gut <- setdiff(gene_list, source_cell$Gene)
  if (length(missing_gut) > 0) {
    source_cell <- dplyr::bind_rows(source_cell, data.frame(
      Gene = missing_gut, Max_AvgExpr = 0,
      Top_CellType = "Not in source scRNA", S_cell_source = 0
    ))
  }

  # Merge receptor info if available
  if (!is.null(S_receptor_df) && nrow(S_receptor_df) > 0) {
    target_cell <- S_receptor_df %>%
      dplyr::select(Gene, n_receptors, top_receptor, max_TropismZ) %>%
      dplyr::mutate(
        S_cell_receptor = dplyr::case_when(
          !is.na(max_TropismZ) & max_TropismZ > 2 ~ 2,
          !is.na(max_TropismZ) & max_TropismZ > 0 ~ 1,
          TRUE ~ 0
        )
      )
    source_cell <- source_cell %>%
      dplyr::left_join(target_cell, by = "Gene") %>%
      dplyr::mutate(
        n_receptors      = ifelse(is.na(n_receptors), 0L, n_receptors),
        S_cell_receptor  = ifelse(is.na(S_cell_receptor), 0, S_cell_receptor),
        S_cell = S_cell_source + S_cell_receptor
      )
  } else {
    source_cell$n_receptors     <- 0L
    source_cell$S_cell_receptor <- 0
    source_cell$S_cell          <- source_cell$S_cell_source
  }

  message(sprintf("  S_cell: %d genes with source scRNA expression",
                  sum(source_cell$Max_AvgExpr > 0.1)))
  source_cell
}

# ---- S_driver: Genetic driver penalty (TCGA survival) ----
# Genes with significant KM log-rank (p < 0.05) receive penalty = 1.
# Lower S_driver = BETTER (penalty-free genes rank first).
# Returns: data.frame(Gene, KM_Logrank_P, S_driver)
.module_S_driver <- function(gene_list, tcga_path = NULL) {
  message("[MODULE] S_driver — TCGA survival penalty")

  if (is.null(tcga_path) || !file.exists(tcga_path)) {
    message("  TCGA data not available — S_driver set to 0 (no penalty)")
    message("  To activate: run prepare_TCGA(gene_list = your_genes) or place")
    message("  a model_df.rds at results/tcga/model_df.rds")
    return(data.frame(
      Gene = gene_list, KM_Logrank_P = 1.0, S_driver = 0,
      stringsAsFactors = FALSE
    ))
  }

  model_df <- readRDS(tcga_path)
  genes_in_tcga <- intersect(gene_list, colnames(model_df))
  coverage_pct <- length(genes_in_tcga) / length(gene_list) * 100
  message(sprintf("  Gene coverage: %d / %d (%.0f%%) in TCGA model_df",
                  length(genes_in_tcga), length(gene_list), coverage_pct))

  if (coverage_pct < 50) {
    message(sprintf(
      "  [WARN] Low coverage. model_df was likely built for a different gene list."))
    message(sprintf(
      "  To fix: source('core/02_Prepare_Data.R'); prepare_TCGA(gene_list = your_genes)"))
    message(sprintf("  Missing genes will receive KM_Logrank_P = 1.0 (no penalty)."))
  }

  km_p <- setNames(rep(1.0, length(gene_list)), gene_list)

  for (g in genes_in_tcga) {
    ev <- as.numeric(model_df[[g]])
    med <- stats::median(ev, na.rm = TRUE)
    if (med > 0 && !all(is.na(ev))) {
      model_df$grp <- ifelse(ev > med, "High", "Low")
      model_df$grp[is.na(ev)] <- NA
      so <- survival::Surv(model_df$time, model_df$status)
      lr <- survival::survdiff(so ~ grp,
                               data = model_df[!is.na(model_df$grp), ])
      km_p[g] <- 1 - stats::pchisq(lr$chisq, df = 1)
    }
  }

  S_driver_df <- data.frame(
    Gene = gene_list, KM_Logrank_P = km_p, stringsAsFactors = FALSE
  ) %>%
    dplyr::mutate(
      survival_penalty = ifelse(KM_Logrank_P < 0.05, 1, 0),
      S_driver = survival_penalty
    )

  n_penalized <- sum(S_driver_df$survival_penalty > 0)
  message(sprintf("  S_driver: %d genes with significant KM (penalty applied)",
                  n_penalized))
  S_driver_df
}

# #############################################################################
#                                                                             #
#   CORE: run_CrossMet_Layer1()                                               #
#                                                                             #
# #############################################################################

#' Run CrossMet-PMN Layer 1: Full-Pool RRA + Paracrine Gate
#'
#' @description
#' Scores ALL input genes through 8 orthogonal biological modules, aggregates
#' module-level ranks via Robust Rank Aggregation (RRA), then applies the
#' organ-blind Paracrine Gate biological filter.
#'
#' **Two-phase architecture:**
#' \enumerate{
#'   \item Full-pool scoring: ALL genes scored through 8 modules → RRA
#'         (maximal statistical power, no pre-filtering)
#'   \item Paracrine Gate: post-hoc biological audit against unified reference
#'         database (CellChatDB + NicheNet LR + HPA Secretome → 2,365 genes)
#' }
#'
#' @section Module Architecture (8 orthogonal dimensions):
#' \describe{
#'   \item{S_meta}{DEG statistics composite (rankZ of logFC + -log10 FDR)}
#'   \item{S_sec}{Secretome + ligand-receptor evidence (CellChatDB, NicheNet, HPA)}
#'   \item{S_source}{Source-organ expression (GTEx colon TPM)}
#'   \item{S_blood}{Blood accessibility (GTEx whole blood + plasma proteome)}
#'   \item{S_receptor}{Target-organ receptor tropism Z-score}
#'   \item{S_tme}{Tumor microenvironment (xCell Spearman correlations)}
#'   \item{S_cell}{Source single-cell RNA-seq expression}
#'   \item{S_driver}{TCGA survival penalty (oncogene/tumor suppressor)}
#' }
#'
#' @param deg_dataframe A data.frame with columns:
#'   \describe{
#'     \item{Gene}{HUGO gene symbol (character)}
#'     \item{logFC}{Log2 fold change (numeric)}
#'     \item{adj.P.Val}{Adjusted P-value / FDR (numeric)}
#'   }
#' @param output_dir Character. Directory to write output files.
#' @param target_organ Character. Target organ used by S_receptor, e.g. "Lung",
#'   "Liver", "Brain", or a GTEx organ column/alias.
#' @param source_organ Character. Source organ used by S_source. Default
#'   "Colon_Transverse" for CRC; set explicitly for external cancer validation.
#' @param target_group Character or NULL. Sample group used by S_tme. Defaults
#'   to CRC_Lung_Met/CRC_Liver_Met only for internal CRC lung/liver runs.
#' @param pmn_cell_types Character vector or NULL. xCell cell types used by S_tme.
#'   NULL uses the default PMN immune/stromal set.
#' @param reference_db_path Character. Path to Paracrine_Reference_DB.rds.
#'   Default auto-detects the bundled copy at `<script_dir>/data/`.
#' @param gtex_path Character or NULL. Path to GTEx gene median TPM .gct.gz.
#'   Default auto-discovers `data/GTEx_gene_median_tpm.gct.gz`.
#' @param nichenet_lr_path Character or NULL. Path to NicheNet LR cache .rds.
#'   Default auto-detects the bundled copy at `<script_dir>/data/`.
#' @param nichenet_lt_path Character or NULL. Path to NicheNet ligand-target
#'   matrix .rds. Default auto-discovers `data/ligand_target_matrix_nsga2r_final.rds`.
#' @param scRNA_path Character or NULL. Path to source-organ scRNA Seurat .rds.
#'   For CRC colon-source runs, the gut scRNA file can be auto-discovered.
#' @param scRNA_celltype_col Character. Metadata column used to group cells in
#'   S_cell. Default "Cell_type".
#' @param xcell_path Character or NULL. Path to xCell scores .rds.
#'   For CRC lung/liver runs, this can be auto-discovered.
#' @param expr_path Character or NULL. Path to expression matrix .rds.
#'   For external validation, pass the matching expression matrix explicitly.
#' @param meta_path Character or NULL. Path to sample metadata .rds.
#'   For external validation, pass the matching sample metadata explicitly.
#' @param tcga_path Character or NULL. Path to TCGA model_df .rds.
#'   Pass an explicit project-specific model for non-CRC validation.
#' @param use_builtin_crc_tcga Logical. If TRUE, the bundled CRC TCGA model is
#'   used automatically for Lung/Liver internal CRC runs only. Default TRUE.
#' @param use_builtin_crc_scrna Logical. If TRUE, prepared CRC gut scRNA is
#'   auto-discovered for Colon/Colon_Transverse source-organ runs only. Default TRUE.
#' @param seed Integer. Random seed for RRA reproducibility. Default 42.
#' @param verbose Logical. Print progress messages. Default TRUE.
#'
#' @return A data.frame with columns:
#'   \describe{
#'     \item{Gene}{HUGO gene symbol}
#'     \item{S_meta, S_sec, S_source, S_blood, S_receptor, S_tme, S_cell, S_driver}{Module raw scores}
#'     \item{Rank_S_meta, ..., Rank_S_driver}{Per-module ranks}
#'     \item{Layer1_RRA_score}{RRA rho score (lower = more consistently high-ranked)}
#'     \item{Layer1_MeanRank}{Mean rank across modules (Borda count)}
#'     \item{Layer1_Rank}{Final rank (1 = best)}
#'     \item{Gate_Pass, Gate_Reason, Gate_Source}{Paracrine Gate audit columns}
#'     \item{RRA_Significant}{TRUE if RRA rho < 0.05}
#'     \item{ParacrineGate_Outcome}{Human-readable gate outcome}
#'   }
#'
#' The result is also written to `output_dir` as:
#' \itemize{
#'   \item FullPool_RRA_Ranking.csv + .rds (all genes with full scoring)
#'   \item ParacrineGate_Final.csv + .rds (all genes with gate audit)
#' }
#'
#' @section Reproducibility:
#' The random seed is set to `seed` (default 42) before RRA computation,
#' ensuring identical \eqn{\rho} values across all machines.
#'
#' @section Missing Data Policy:
#' Modules whose external data is unavailable contribute zero scores and log a
#' `[SKIP]` message. RRA adapts to the available module count automatically.
#' S_meta is the only module guaranteed to run (computed from `deg_dataframe`).
#'
#' @examples
#' \dontrun{
#' # One-click workflow (after running source('core/02_Prepare_Data.R'))
#' source("core/01_Run_Layer1_Pipeline.R")
#'
#' deg <- read.csv("lung_degs.csv")
#' result <- run_CrossMet_Layer1(
#'   deg_dataframe = deg,
#'   output_dir    = "results/lung/",
#'   target_organ  = "Lung"
#' )
#' # All 8 modules auto-activate if 02_Prepare_Data.R outputs exist.
#'
#' # Minimal usage (only bundled data — 2 modules active)
#' result <- run_CrossMet_Layer1(
#'   deg_dataframe = deg,
#'   output_dir    = "results/lung/",
#'   target_organ  = "Lung",
#'   gtex_path     = NULL  # explicitly disable GTEx
#' )
#' }
#'
#' @export
run_CrossMet_Layer1 <- function(
    deg_dataframe,
    output_dir,
    target_organ        = "Lung",
    source_organ        = "Colon_Transverse",
    target_group        = NULL,
    pmn_cell_types      = NULL,
    reference_db_path   = .BUNDLED_DB_PATH,
    gtex_path           = .auto_path("data/GTEx_gene_median_tpm.gct.gz"),
    nichenet_lr_path    = .BUNDLED_NN_PATH,
    nichenet_lt_path    = .auto_path("data/ligand_target_matrix_nsga2r_final.rds"),
    scRNA_path          = NULL,
    scRNA_celltype_col  = "Cell_type",
    xcell_path          = NULL,
    expr_path           = NULL,
    meta_path           = NULL,
    tcga_path           = NULL,
    use_builtin_crc_tcga = TRUE,
    use_builtin_crc_scrna = TRUE,
    seed                = 42,
    verbose             = TRUE) {

  # ---- Argument validation ----
  target_organ <- target_organ[1]
  source_organ <- source_organ[1]
  if (is.null(target_group) && target_organ %in% c("Lung", "Liver")) {
    target_group <- if (target_organ == "Lung") "CRC_Lung_Met" else "CRC_Liver_Met"
  }
  if (is.null(tcga_path) && isTRUE(use_builtin_crc_tcga) &&
      target_organ %in% c("Lung", "Liver") && file.exists(.BUNDLED_TCGA_PATH)) {
    tcga_path <- .BUNDLED_TCGA_PATH
  }
  crc_tme_group <- !is.null(target_group) && target_group %in% c("CRC_Lung_Met", "CRC_Liver_Met")
  if (crc_tme_group) {
    if (is.null(xcell_path)) xcell_path <- .auto_path("results/xcell/Phase3_xCell_scores.rds")
    if (is.null(expr_path)) expr_path <- .auto_path("results/geo/expr_symbol.rds")
    if (is.null(meta_path)) meta_path <- .auto_path("results/geo/metadata.rds")
  }
  if (is.null(scRNA_path) && isTRUE(use_builtin_crc_scrna) &&
      source_organ %in% c("Colon", "Colon_Transverse")) {
    scRNA_path <- .auto_path("results/scRNA/gut_seurat.rds")
  }

  if (missing(deg_dataframe) || is.null(deg_dataframe)) {
    stop("[ERROR] deg_dataframe is required.")
  }

  required_cols <- c("Gene", "logFC", "adj.P.Val")
  missing_cols  <- setdiff(required_cols, colnames(deg_dataframe))
  if (length(missing_cols) > 0) {
    stop(sprintf(
      "[ERROR] deg_dataframe missing required columns: %s",
      paste(missing_cols, collapse = ", ")
    ))
  }

  # ---- Setup ----
  if (verbose) {
    message("\n=============================================================")
    message("  CrossMet-PMN Layer 1 Pipeline v1.0.0")
    message("=============================================================")
    message(sprintf("  Target organ: %s", target_organ))
    message(sprintf("  Source organ: %s", source_organ))
    message(sprintf("  TME group:    %s", ifelse(is.null(target_group), "<not provided>", target_group)))
    message(sprintf("  Input genes:  %d", nrow(deg_dataframe)))
  }

  # ---- Data cleaning ----
  if (verbose) message("\n[INFO] Data cleaning...")

  deg_df <- deg_dataframe[, required_cols]
  colnames(deg_df) <- c("Gene", "logFC", "adj.P.Val")

  # Remove rows with NA gene symbol
  deg_df <- deg_df[!is.na(deg_df$Gene) & deg_df$Gene != "", ]

  # Convert gene symbols to UPPERCASE (prevents case-mismatch false negatives)
  deg_df$Gene <- toupper(deg_df$Gene)

  # Remove duplicate genes (keep first occurrence)
  if (any(duplicated(deg_df$Gene))) {
    n_dup <- sum(duplicated(deg_df$Gene))
    if (verbose) message(sprintf("  Removed %d duplicate gene entries", n_dup))
    deg_df <- deg_df[!duplicated(deg_df$Gene), ]
  }

  # Remove genes with NA logFC or FDR
  n_before <- nrow(deg_df)
  deg_df <- deg_df[!is.na(deg_df$logFC) & !is.na(deg_df$adj.P.Val), ]
  if (nrow(deg_df) < n_before && verbose) {
    message(sprintf("  Removed %d genes with NA logFC/FDR", n_before - nrow(deg_df)))
  }

  ALL_GENES <- deg_df$Gene
  N_GENES   <- length(ALL_GENES)

  if (N_GENES < 5) {
    stop(sprintf(
      "[ERROR] Only %d valid genes after cleaning. Need at least 5 for RRA.",
      N_GENES
    ))
  }

  if (verbose) message(sprintf("  Valid genes after cleaning: %d", N_GENES))

  # ---- Create output directory ----
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
    if (verbose) message(sprintf("[INFO] Created output directory: %s", output_dir))
  }

  # ---- Package dependency check ----
  if (verbose) message("\n[INFO] Checking package dependencies...")
  .check_packages(stop_on_missing = TRUE)
  if (verbose) message("  All required packages available.")

  # ---- Load libraries ----
  suppressPackageStartupMessages({
    library(CellChat)
    library(RobustRankAggreg)
    library(dplyr)
    library(tidyr)
    library(survival)
  })

  # ---- Phase 1: Full-Pool Scoring ----
  if (verbose) {
    message("\n=============================================================")
    message(sprintf("  PHASE 1: Full-Pool Scoring (%d modules x %d genes)", 8, N_GENES))
    message("=============================================================")
  }

  # -- 1a: LR Mining --
  if (verbose) message("\n[INFO] Step 1a: Ligand-Receptor mining")
  lr_data <- .mine_ligand_receptors(ALL_GENES, nichenet_lr_path)

  # -- 1b: S_meta --
  S_meta_df <- .module_S_meta(deg_df)

  # -- 1c: S_sec --
  S_sec_df <- .module_S_sec(ALL_GENES, lr_data, reference_db_path, nichenet_lt_path)

  # -- 1d: S_source --
  S_source_df <- .module_S_source(ALL_GENES, gtex_path, source_organ)

  # -- 1e: S_blood --
  S_blood_df <- .module_S_blood(ALL_GENES, gtex_path, reference_db_path)

  # -- 1f: S_receptor --
  S_receptor_df <- .module_S_receptor(ALL_GENES, lr_data, gtex_path, target_organ)

  # -- 1g: S_tme --
  S_tme_df <- .module_S_tme(ALL_GENES, xcell_path, expr_path, meta_path,
                            target_group, pmn_cell_types)

  # -- 1h: S_cell --
  S_cell_df <- .module_S_cell(ALL_GENES, scRNA_path, S_receptor_df, scRNA_celltype_col)

  # -- 1i: S_driver --
  S_driver_df <- .module_S_driver(ALL_GENES, tcga_path)

  # ---- Assemble full-pool score matrix ----
  if (verbose) message("\n[INFO] Assembling full-pool score matrix...")

  .extract_vec <- function(df, col_name) {
    if (!col_name %in% colnames(df)) {
      stop(sprintf(
        "[ERROR] Column '%s' not found in module output. Available columns: %s",
        col_name, paste(colnames(df), collapse = ", ")
      ))
    }
    v <- setNames(df[[col_name]], df$Gene)
    v[ALL_GENES]
  }

  score_matrix <- data.frame(
    Gene       = ALL_GENES,
    S_meta     = .extract_vec(S_meta_df, "S_meta"),
    S_sec      = .extract_vec(S_sec_df, "S_sec"),
    S_source   = .extract_vec(S_source_df, "S_source"),
    S_blood    = .extract_vec(S_blood_df, "S_blood"),
    S_receptor = .extract_vec(S_receptor_df, "S_receptor"),
    S_tme      = .extract_vec(S_tme_df, "S_tme"),
    S_cell     = .extract_vec(S_cell_df, "S_cell"),
    S_driver   = .extract_vec(S_driver_df, "S_driver"),
    stringsAsFactors = FALSE
  )

  # Replace NA/Inf with column minimum (worst score)
  module_names <- c("S_meta", "S_sec", "S_source", "S_blood",
                    "S_receptor", "S_tme", "S_cell", "S_driver")
  for (col in module_names) {
    score_matrix[[col]] <- .clamp_na_inf(score_matrix[[col]])
  }

  # ---- Per-module ranking ----
  if (verbose) message("[INFO] Computing per-module ranks...")

  for (sn in module_names) {
    rn <- paste0("Rank_", sn)
    v  <- score_matrix[[sn]]
    if (sn == "S_driver") {
      # S_driver is a penalty: lower = better.
      # rank() already puts lower values at rank 1 — no reversal needed.
      score_matrix[[rn]] <- rank(v, na.last = "keep", ties.method = "average")
    } else {
      # Higher score = better → negate for ranking
      score_matrix[[rn]] <- rank(-v, na.last = "keep", ties.method = "average")
    }
  }

  # ---- Robust Rank Aggregation (RRA) ----
  # Detect how many modules have non-zero variance
  module_var <- sapply(module_names, function(sn) {
    stats::var(score_matrix[[sn]], na.rm = TRUE)
  })
  active_modules <- module_names[module_var > 0]
  if (verbose) {
    message(sprintf(
      "[INFO] Running RRA for N=%d genes across %d active modules (%d total)",
      N_GENES, length(active_modules), length(module_names)
    ))
    if (length(active_modules) < length(module_names)) {
      message(sprintf(
        "  Inactive modules (zero variance, skipped in RRA): %s",
        paste(setdiff(module_names, active_modules), collapse = ", ")
      ))
    }
  }
  if (length(active_modules) == 0) {
    stop("[ERROR] No active scoring modules after preprocessing; RRA cannot run.")
  }
  if (length(active_modules) < 3) {
    warning(sprintf(
      "Only %d active modules are available. Results are exploratory and should not be over-interpreted.",
      length(active_modules)
    ), call. = FALSE)
  }

  set.seed(seed)

  rank_lists <- lapply(active_modules, function(sn) {
    rn <- paste0("Rank_", sn)
    r  <- score_matrix[[rn]]
    names(r) <- score_matrix$Gene
    r <- r[!is.na(r)]
    names(r)[order(r, names(r))]
  })
  names(rank_lists) <- active_modules

  rra_res   <- aggregateRanks(rank_lists, N = N_GENES, method = "RRA")
  borda_res <- aggregateRanks(rank_lists, N = N_GENES, method = "mean")

  score_matrix$Layer1_RRA_score <- rra_res$Score[match(score_matrix$Gene, rra_res$Name)]
  score_matrix$Layer1_MeanRank  <- borda_res$Score[match(score_matrix$Gene, borda_res$Name)]
  score_matrix <- score_matrix[order(score_matrix$Layer1_RRA_score), ]
  score_matrix$Layer1_Rank <- seq_len(nrow(score_matrix))

  # ---- Phase 1 summary ----
  if (verbose) {
    message(sprintf("\n----- Full-Pool RRA Ranking (N=%d) — Top 15 -----", N_GENES))
    message(sprintf("%-4s %-14s %10s %10s", "Rank", "Gene", "RRA_rho", "MeanRank"))
    message(paste(rep("-", 42), collapse = ""))
    for (i in seq_len(min(15, nrow(score_matrix)))) {
      message(sprintf("%-4d %-14s %10.4f %10.4f",
        score_matrix$Layer1_Rank[i],
        score_matrix$Gene[i],
        score_matrix$Layer1_RRA_score[i],
        score_matrix$Layer1_MeanRank[i]))
    }
  }

  # ---- Save Phase 1 result ----
  rra_path <- file.path(output_dir, "FullPool_RRA_Ranking.csv")
  write.csv(score_matrix, rra_path, row.names = FALSE)
  saveRDS(score_matrix, file.path(output_dir, "FullPool_RRA_Ranking.rds"))
  if (verbose) message(sprintf("\n[INFO] Saved: %s", rra_path))

  # ==========================================================================
  # PHASE 2: Paracrine Gate
  # ==========================================================================
  if (verbose) {
    message("\n=============================================================")
    message("  PHASE 2: Paracrine Gate (organ-blind biological filter)")
    message("=============================================================")
    message("  Reference DB: CellChatDB + NicheNet LR + HPA Secretome")
    message("  Applied AFTER RRA — no organ-specific hardcoding.")
  }

  if (!file.exists(reference_db_path)) {
    message(sprintf(
      "[ERROR] Paracrine Reference DB not found: %s\n",
      reference_db_path
    ))
    message("  Paracrine Gate SKIPPED. Run 00_Prepare_KnowledgeBase.R first.")
  } else {
    score_matrix <- apply_paracrine_gate(score_matrix, reference_db_path)

    # ---- Gate audit ----
    if (verbose) {
      n_gate_pass <- sum(score_matrix$Gate_Pass)
      n_sig_pass  <- sum(score_matrix$RRA_Significant & score_matrix$Gate_Pass)
      n_sig_total <- sum(score_matrix$RRA_Significant)

      message(sprintf("\n----- Paracrine Gate Audit -----"))
      message(sprintf("  RRA-significant (rho < 0.05): %d genes", n_sig_total))
      message(sprintf("  Gate PASS:                   %d genes", n_gate_pass))
      message(sprintf("  RRA-sig + Gate PASS:         %d genes", n_sig_pass))

      sig_genes <- score_matrix[score_matrix$RRA_Significant, ]
      if (nrow(sig_genes) > 0) {
        message(sprintf("\n  %-4s %-14s %10s %-20s  %s",
                        "RRA", "Gene", "rho", "Gate_Source", "Gate"))
        message(paste(rep("-", 72), collapse = ""))
        for (i in seq_len(nrow(sig_genes))) {
          message(sprintf("  %-4d %-14s %10.4f %-20s  %s",
            sig_genes$Layer1_Rank[i],
            sig_genes$Gene[i],
            sig_genes$Layer1_RRA_score[i],
            ifelse(is.na(sig_genes$Gate_Source[i]), "—", sig_genes$Gate_Source[i]),
            sig_genes$ParacrineGate_Outcome[i]))
        }
      }

      eliminated <- score_matrix[score_matrix$RRA_Significant & !score_matrix$Gate_Pass, ]
      if (nrow(eliminated) > 0) {
        message(sprintf("\n  RRA-significant ELIMINATED by Paracrine Gate:"))
        for (i in seq_len(nrow(eliminated))) {
          message(sprintf("    %s (rho=%.4f, Rank #%d) → %s",
            eliminated$Gene[i], eliminated$Layer1_RRA_score[i],
            eliminated$Layer1_Rank[i], eliminated$Gate_Reason[i]))
        }
      }
    }
  }

  # ---- Save final result ----
  final_path <- file.path(output_dir, "ParacrineGate_Final.csv")
  write.csv(score_matrix, final_path, row.names = FALSE)
  saveRDS(score_matrix, file.path(output_dir, "ParacrineGate_Final.rds"))
  if (verbose) message(sprintf("\n[INFO] Saved: %s", final_path))

  # ---- Final report ----
  if (verbose) {
    message("\n=============================================================")
    message("  CrossMet-PMN Layer 1 — COMPLETE")
    message("=============================================================")
    message(sprintf("  Full pool scored:      %d genes (8 modules)", N_GENES))
    message(sprintf("  Active modules in RRA: %d / %d", length(active_modules),
                    length(module_names)))
    message(sprintf("  RRA rho < 0.05:        %d genes",
                    sum(score_matrix$RRA_Significant)))
    if ("Gate_Pass" %in% colnames(score_matrix)) {
      message(sprintf("  Gate PASS:             %d genes",
                      sum(score_matrix$Gate_Pass)))
      message(sprintf("  RRA-sig + Gate PASS:   %d genes",
                      sum(score_matrix$RRA_Significant & score_matrix$Gate_Pass)))
    }
    message(sprintf("  Output:                %s", output_dir))
    message("=============================================================")
  }

  invisible(score_matrix)
}

# =============================================================================
# End of 01_Run_Layer1_Pipeline.R
# =============================================================================
