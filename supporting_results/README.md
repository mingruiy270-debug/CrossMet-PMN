# Recorded supporting results

These tables give the recorded results for shortlist retrieval, resource sensitivity, expression-test calibration, paired LCM measurements and recurrence-site comparisons. The 222 records in `examples/report_context` supply accompanying context. Multiple configurations from one cohort share their study identity.

The source locators beginning with `historical_v1.21:` or `scientific_record:` identify the table or procedure that generated a record. Use the factor weights, evaluation matrix and curves to check reported shortlist metrics. The simulation and LCM tables report completed experiments.

For the exploratory three-study CRC comparison, the changes in supported liver factors at 20 eligible genes were +1 in GSE14297, 0 in GSE41258 and −1 in GSE6988 relative to the single-study source ranking. The formal ranking profiles remain D1 and source_D.

Files and original row counts:

- `calibration.tsv`: 20 rows
- `resource_sensitivity.tsv`: 56 rows
- `evaluation_matrix.tsv.gz`: 5662 rows
- `factor_recovery.tsv`: 2580 rows
- `budget_curves.tsv.gz`: 68000 rows
- `source_LCM.tsv`: 4 rows
- `organ_association.tsv`: 44 rows
- `interpretation_changes.tsv`: 42 rows
