# CrossMet-PMN Layer 1 Data Interface Manual

This document describes the files required by the CrossMet-PMN Layer 1 workflow, which files are bundled in the public-ready release, and how external validation projects should be converted into standard inputs.

## 1. Minimal Layer 1 Run

The main function is:

```r
source("core/01_Run_Layer1_Pipeline.R")

result <- run_CrossMet_Layer1(
  deg_dataframe = deg_df,
  output_dir    = "results/layer1_output",
  target_organ  = "Lung",
  source_organ  = "Colon_Transverse"
)
```

The input `deg_dataframe` must contain:

| Column | Meaning |
|---|---|
| `Gene` | HGNC gene symbol |
| `logFC` | Differential-expression effect size |
| `adj.P.Val` | Adjusted P value or FDR |

The output directory contains:

- `FullPool_RRA_Ranking.csv`
- `ParacrineGate_Final.csv`
- RDS copies of the same tables for downstream R use

## 2. Bundled Small Reference Files

The release includes the following lightweight files in `core/data/`:

| File | Role | Included |
|---|---|---|
| `Paracrine_Reference_DB.rds` | Unified paracrine-gate reference database | Yes |
| `lr_network_human_21122021.rds` | Lightweight NicheNet ligand-receptor cache | Yes |
| `GTEx_Builtin_OrganExpr.rds` | Reduced GTEx organ-expression cache | Yes |
| `TCGA_ModelDF_COAD_READ.rds` | CRC-specific TCGA survival-context model table | Yes |

These files support a compact and auditable Layer 1 run without placing large third-party resources in Git history.

## 3. Optional Large Resources

The following optional resources should be placed in the top-level `data/` directory when running extended workflows:

| File | Role | GitHub policy |
|---|---|---|
| `GTEx_gene_median_tpm.gct.gz` | Full GTEx tissue median TPM matrix | Do not commit; download from original source or manuscript archive |
| `ligand_target_matrix_nsga2r_final.rds` | Full NicheNet ligand-target potential matrix | Do not commit; download from original source or manuscript archive |

The core pipeline degrades gracefully if these files are unavailable. The lightweight GTEx and ligand-receptor caches remain sufficient for smoke testing and compact Layer 1 demonstrations.

## 4. Layer 1 Modules and Data Requirements

| Module | Purpose | Minimal status |
|---|---|---|
| `S_meta` | DEG strength based on effect size and adjusted P value | Always active from `deg_dataframe` |
| `S_sec` | Secretome and ligand-receptor evidence | Active with bundled paracrine/LR references |
| `S_source` | Source-organ expression context | Active with bundled GTEx cache |
| `S_blood` | Blood accessibility context | Active with bundled GTEx cache |
| `S_receptor` | Target-organ receptor context | Active with bundled GTEx and LR cache |
| `S_tme` | Bulk TME correlation context | Requires user-provided expression, metadata and xCell scores |
| `S_cell` | Source-tissue single-cell expression context | Requires user-provided Seurat object |
| `S_driver` | Clinical driver penalty | Active for CRC with bundled TCGA model table; rebuild for other cancers |

Modules without required external data are set to zero and are skipped during rank aggregation if they contain no variance.

## 5. External Validation Input Convention

External projects should be converted into this structure before running Layer 1:

```text
external/
  ProjectName/
    raw/
    deg/
      deg_input.csv
    bulk/
      expr_symbol.rds
      metadata.rds
    xcell/
      xcell_scores.rds
    scrna/
      source_seurat.rds
    tcga/
      model_df_PROJECT.rds
    layer1_output/
    adapter_manifest.tsv
```

For non-CRC analyses, avoid mixing CRC cached context into the external run:

```r
result <- run_CrossMet_Layer1(
  deg_dataframe = deg_df,
  output_dir = "external/ProjectName/layer1_output",
  target_organ = "Brain",
  source_organ = "Skin",
  use_builtin_crc_tcga = FALSE,
  use_builtin_crc_scrna = FALSE
)
```

## 6. Reproducibility Checklist

Before depositing a manuscript release, record:

- repository URL and commit hash,
- release tag,
- Zenodo/OSF DOI if used,
- R version and package versions,
- checksums for final source-data tables,
- source table used for each scripted figure panel.

