# CrossMet-PMN

CrossMet-PMN is a computational framework for prioritizing candidate mediators of organotropic pre-metastatic niche biology. This public-ready release contains the Layer 1 rank engine, lightweight built-in reference files, data-preparation utilities, and smoke-test code required to reproduce the core candidate-prioritization workflow.

The repository is intentionally structured as a small, auditable code release. Large reference resources and raw omics data should be obtained from their original sources or deposited as versioned release assets with checksums.

## Repository Layout

```text
CrossMet-PMN/
  core/
    01_Run_Layer1_Pipeline.R
    02_Prepare_Data.R
    03_Build_Custom_TCGA_Model.R
    04_External_Data_Adapter.R
    README_DATA.md
    _test_verify.R
    data/
      Paracrine_Reference_DB.rds
      lr_network_human_21122021.rds
      GTEx_Builtin_OrganExpr.rds
      TCGA_ModelDF_COAD_READ.rds
  data/
    README.md
  external/
    README.md
  examples/
    example_layer1_minimal.R
  reproducibility/
    sessionInfo_template.R
  results/
  docs/
    DATA_AVAILABILITY.md
    MANIFEST.tsv
    SOFTWARE_REPRODUCIBILITY.md
```

## Core Workflow

The main entry point is `run_CrossMet_Layer1()`:

```r
source("core/01_Run_Layer1_Pipeline.R")

result <- run_CrossMet_Layer1(
  deg_dataframe = deg_df,
  output_dir    = "results/layer1_output",
  target_organ  = "Lung",
  source_organ  = "Colon_Transverse"
)
```

The input DEG table must contain:

- `Gene`: HGNC gene symbol.
- `logFC`: numeric log-fold-change statistic.
- `adj.P.Val`: adjusted P value or FDR.

Layer 1 scores candidates across eight evidence modules and then applies a post-ranking paracrine compatibility gate. The bundled reference files support the minimal reproducible workflow; optional full-scale resources can be supplied to activate additional data-rich modules.

## Dependencies

Required R packages for the core ranking workflow:

- `RobustRankAggreg`
- `CellChat`
- `dplyr`
- `tidyr`
- `ggplot2`
- `survival`

Optional packages used by preparation or external-adapter scripts:

- `Seurat`
- `GEOquery`
- `limma`
- `xCell`
- `TCGAbiolinks`
- `SummarizedExperiment`

Before public release, record the exact R version and package versions using `reproducibility/sessionInfo_template.R`. If possible, add an `renv.lock` file generated from the final analysis environment.

## Data Policy

This release includes only lightweight derived reference caches required for the core workflow. Large resources should not be committed to the normal Git history.

Included:

- `core/data/Paracrine_Reference_DB.rds`
- `core/data/lr_network_human_21122021.rds`
- `core/data/GTEx_Builtin_OrganExpr.rds`
- `core/data/TCGA_ModelDF_COAD_READ.rds`

Excluded from Git:

- Full GTEx median TPM matrix.
- Full NicheNet ligand-target matrix.
- Raw protected or license-restricted omics data.
- Local `.RData`, `.Rhistory`, temporary diagnostics, and figure-output folders.

See `docs/DATA_AVAILABILITY.md` for the release policy.

## Smoke Test

From the repository root:

```r
source("core/_test_verify.R")
```

or:

```bash
Rscript core/_test_verify.R
```

The smoke test writes only to a temporary directory and checks that the pipeline can score a minimal DEG input, apply the paracrine gate, and accept an external target-organ alias.

## Peer-Review Access

For manuscript submission, the recommended workflow is:

1. push this folder to a clean private GitHub repository;
2. create an anonymized read-only mirror for peer review using Anonymous GitHub;
3. upload a frozen `CrossMet-PMN_code_review.zip` archive through the journal submission system as a backup;
4. after acceptance, make the GitHub repository public and archive release `v1.0.0` on Zenodo or OSF.

See `docs/PEER_REVIEW_ACCESS.md` for submission-time and post-acceptance Code Availability wording.

## Reproducibility Notes

- Use relative paths from the repository root.
- Do not commit local absolute paths.
- Keep scripted figure source-data tables versioned alongside figure scripts or in an associated Zenodo/OSF archive.
- For manuscript consistency, the final Fig. 2C, Fig. 3C, Fig. 3F and Supplementary Table 4 source tables should all reference the same locked Layer 1 ranking release.
- Replace the placeholders in `docs/SOFTWARE_REPRODUCIBILITY.md` with the public GitHub URL, commit hash, Zenodo DOI and package-version report before submission.

## License

Code is released under the MIT License. Before public deposition, confirm that all authors approve the license choice and that bundled derived reference files are compatible with the data-use terms of their original sources.
