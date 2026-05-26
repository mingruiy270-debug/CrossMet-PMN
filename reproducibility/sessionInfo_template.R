# Record the final analysis environment.
# Run from the repository root after installing all packages used for the manuscript.

dir.create("reproducibility", showWarnings = FALSE, recursive = TRUE)
out_file <- file.path("reproducibility", "sessionInfo.txt")

sink(out_file)
cat("CrossMet-PMN software environment\n")
cat("Generated:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), "\n\n")
print(sessionInfo())
sink()

message("Wrote: ", normalizePath(out_file, mustWork = FALSE))

