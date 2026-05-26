# Optional Large Data Directory

This directory is reserved for optional large resources that should not be committed to Git history.

Expected optional files:

- `GTEx_gene_median_tpm.gct.gz`: full GTEx tissue median TPM matrix, obtained from the original GTEx source.
- `ligand_target_matrix_nsga2r_final.rds`: full NicheNet ligand-target matrix, obtained from the original NicheNet release or a manuscript-associated archive.

The core workflow can run with the lightweight caches shipped under `core/data/`. Place full resources here only when running extended data-preparation workflows.

