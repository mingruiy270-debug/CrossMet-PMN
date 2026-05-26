# External Validation Workspace

Use this directory for independent validation datasets after converting them into the standard CrossMet-PMN input format.

Recommended structure:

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

For non-CRC external analyses, explicitly set:

```r
use_builtin_crc_tcga  = FALSE
use_builtin_crc_scrna = FALSE
```

This prevents CRC-specific cached background data from being mixed into external cancer-type validation.

