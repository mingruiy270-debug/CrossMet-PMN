# CrossMet-PMN Layer 1 smoke verification
# Runs from any working directory and writes only to tempdir().

cmd_args <- commandArgs(trailingOnly = FALSE)
file_arg <- sub("^--file=", "", cmd_args[grepl("^--file=", cmd_args)])
script_dir <- if (length(file_arg) > 0) {
  dirname(normalizePath(file_arg[1]))
} else {
  tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) getwd())
}
source(file.path(script_dir, "01_Run_Layer1_Pipeline.R"))

pass <- 0L
fail <- 0L
check <- function(label, observed, expected = TRUE) {
  ok <- identical(observed, expected)
  if (ok) {
    pass <<- pass + 1L
    cat(sprintf("[PASS] %s\n", label))
  } else {
    fail <<- fail + 1L
    cat(sprintf("[FAIL] %s | observed=%s expected=%s\n",
                label, paste(observed, collapse = ","), paste(expected, collapse = ",")))
  }
}

deg_input <- data.frame(
  Gene = c("GDF15", "MXRA5", "PDGFB", "PAICS", "HMGB3", "AHCY", "S100A11", "GSTP1"),
  logFC = c(2.1, 1.8, 1.3, 1.2, 2.5, 1.1, 2.0, 1.6),
  adj.P.Val = c(1e-5, 2e-4, 0.01, 0.02, 1e-6, 0.03, 1e-5, 5e-4),
  stringsAsFactors = FALSE
)

out_dir <- file.path(tempdir(), "crossmet_pmn_layer1_smoke")
result <- run_CrossMet_Layer1(
  deg_dataframe = deg_input,
  output_dir = out_dir,
  target_organ = "Lung",
  source_organ = "Colon_Transverse",
  verbose = FALSE
)

check("row count preserved", nrow(result), nrow(deg_input))
check("MXRA5 passes Paracrine Gate", result$Gate_Pass[result$Gene == "MXRA5"], TRUE)
check("HMGB3 fails Paracrine Gate", result$Gate_Pass[result$Gene == "HMGB3"], FALSE)
check("Gate failure text is not duplicated",
      grepl("ELIMINATED - ELIMINATED|ELIMINATED .* ELIMINATED",
            result$ParacrineGate_Outcome[result$Gene == "HMGB3"]),
      FALSE)
check("S_receptor active", stats::var(result$S_receptor, na.rm = TRUE) > 0, TRUE)

external_ok <- tryCatch({
  run_CrossMet_Layer1(
    deg_dataframe = deg_input,
    output_dir = file.path(tempdir(), "crossmet_pmn_layer1_external_smoke"),
    target_organ = "Brain",
    source_organ = "Skin",
    target_group = NULL,
    tcga_path = NULL,
    use_builtin_crc_tcga = FALSE,
    use_builtin_crc_scrna = FALSE,
    verbose = FALSE
  )
  TRUE
}, error = function(e) {
  message("[FAIL] external target smoke error: ", conditionMessage(e))
  FALSE
})
check("external target organ alias accepted", external_ok, TRUE)

cat(sprintf("\nTOTAL: %d PASS, %d FAIL\n", pass, fail))
if (fail > 0L) stop(sprintf("%d smoke checks failed", fail))
