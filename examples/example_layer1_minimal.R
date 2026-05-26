# Minimal CrossMet-PMN Layer 1 example.
# Run from the repository root:
#   Rscript examples/example_layer1_minimal.R

source(file.path("core", "01_Run_Layer1_Pipeline.R"))

deg_df <- data.frame(
  Gene = c("AHCY", "MXRA5", "GDF15", "S100A11", "GSTP1", "HMGB3", "PAICS", "PDGFB"),
  logFC = c(1.1, 1.8, 2.1, 2.0, 1.6, 2.5, 1.2, 1.3),
  adj.P.Val = c(0.030, 0.0002, 0.00001, 0.00001, 0.0005, 0.000001, 0.020, 0.010),
  stringsAsFactors = FALSE
)

result <- run_CrossMet_Layer1(
  deg_dataframe = deg_df,
  output_dir = file.path("results", "example_layer1_minimal"),
  target_organ = "Lung",
  source_organ = "Colon_Transverse",
  verbose = TRUE
)

print(result[, c("Gene", "RRA_Rank", "RRA_Rho", "Gate_Pass", "ParacrineGate_Outcome")])
