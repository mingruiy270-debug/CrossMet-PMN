# Data Availability and Release Boundaries

## Included in the Public-Ready Core Release

The following lightweight derived files are included to support the core Layer 1 workflow:

| File | Purpose | Release status |
|---|---|---|
| `core/data/Paracrine_Reference_DB.rds` | Unified paracrine reference used by the paracrine compatibility gate | Included |
| `core/data/lr_network_human_21122021.rds` | Lightweight ligand-receptor cache | Included |
| `core/data/GTEx_Builtin_OrganExpr.rds` | Reduced GTEx organ-expression cache used by source/target-organ modules | Included |
| `core/data/TCGA_ModelDF_COAD_READ.rds` | CRC-specific model table for internal survival-context scoring | Included |

## Excluded from Git History

The following files should not be committed to the normal Git repository:

| File pattern | Reason | Recommended access route |
|---|---|---|
| `data/GTEx_gene_median_tpm.gct.gz` | Large full reference file; original data source has its own access terms | Download from original GTEx source or manuscript archive |
| `data/ligand_target_matrix_nsga2r_final.rds` | Large NicheNet ligand-target matrix | Download from original NicheNet release or manuscript archive |
| Raw single-cell, spatial or bulk omics data | May be large, accession-controlled or subject to third-party terms | Public repositories and accession IDs |
| Local figure outputs and temporary diagnostics | Generated artifacts; not needed for algorithmic release | Rebuild from scripts or deposit selected source data |

## Recommended Manuscript Archive

For submission, archive the following as versioned supplementary source-data assets:

- Locked Layer 1 ranking tables used by Fig. 2C, Fig. 3C, Fig. 3F and Supplementary Table 4.
- Source-data CSV files for all scripted main-figure panels.
- Final figure script directory or a reproducible snapshot of the scripted panels.
- Checksums for every archived source-data table.

Before publication, replace the placeholder repository/archive identifiers with the final GitHub commit hash and Zenodo/OSF DOI.

