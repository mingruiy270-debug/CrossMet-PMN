# Recorded supporting results

These tables give the recorded results for shortlist retrieval, resource sensitivity, expression-test calibration, paired LCM measurements and recurrence-site comparisons. The 222 records in `examples/report_context` supply accompanying context. Multiple configurations from one cohort share their study identity.

## Finding a source record

The evaluation matrix has 5,440 recovery rows and 222 supplementary records. Each `row_id` identifies one result.

- For recovery rows, `scientific_record:` identifies the originating analysis. These identifiers are provenance labels, not paths to downloaded files. The original selection is recorded in `source_row_key`. The matrix contains the reported values. For the strict reference sets in the 16 external CRC and PDAC configurations, join [budget curves](budget_curves.tsv.gz) by scenario, track, method, budget and label version. The [factor table](factor_recovery.tsv) shows the individual weights at budget 20.
- For supplementary records, match `row_id` to `context_id` in [the accompanying records](../examples/report_context/source_records.jsonl.gz). Each record contains the original analysis identifier, selector and values. The corresponding `payload_json` in [the context table](../examples/report_context/records.tsv) contains the same values.
- The [interpretation table](interpretation_changes.tsv) stores the earlier interpretation in `old_claim_json` next to the current interpretation. Its analysis identifiers use the same `scientific_record:` convention.

For the exploratory three-study CRC comparison, the changes in supported liver factors at 20 eligible genes were +1 in GSE14297, 0 in GSE41258 and −1 in GSE6988 relative to the single-study source ranking. The formal ranking profiles remain D1 and source_D.

## Reading the paper alongside the data

| Paper location | File and selection |
|---|---|
| Methods §§2.2 and 2.4–2.5 | [Resource provenance, Table S1a](resource_provenance.tsv) and [receiver decisions, Table S1d](receiver_adjudications.tsv). The evidence column refers to the cited assay. The action column determines how each unit enters scoring or eligibility. |
| Fig. 3d and Table S6d | [Resource sensitivity](resource_sensitivity.tsv). Select `k=20`. The expanded union is the starting set for deletion. Overlap is measured against the default full-pool list. |
| Fig. 4 and Table S3c | [Evaluation matrix](evaluation_matrix.tsv.gz), [factor weights](factor_recovery.tsv) and [curves](budget_curves.tsv.gz). Use `GSE14297_available_moderated` or `GSE6988_available_moderated`, `E1_E2` and budget 20. Use `strict_exact` in the matrix. The six runnable examples include GSE6988. GSE14297 is supplied as recorded results. |
| Fig. 5b–c | [LCM measurements](source_LCM.tsv), `frozen_union`. Of 67 selected genes, 53 had measurable directional predictions and 48 agreed with the paired tissue measurements. The deposited-data reanalysis used 66 GEO patient-ID pairs. |
| Fig. 5d–e and Table S4b | [Organ association](organ_association.tsv), `main_gene_z` / `source_D`. The difference between the 7 liver and 10 lung recurrence cases was 0.0339 (95% bootstrap interval −0.0890 to 0.1493, exact two-sided P = 0.568). |
| Fig. S4 and Table S5f | [Expression-test calibration and power](calibration.tsv) for the specified simulation settings. |

## Record counts

- `resource_provenance.tsv`: 8 rows
- `receiver_adjudications.tsv`: 18 rows
- `calibration.tsv`: 20 rows
- `resource_sensitivity.tsv`: 56 rows
- `evaluation_matrix.tsv.gz`: 5662 rows
- `factor_recovery.tsv`: 2580 rows
- `budget_curves.tsv.gz`: 68000 rows
- `source_LCM.tsv`: 4 rows
- `organ_association.tsv`: 44 rows
- `interpretation_changes.tsv`: 42 rows
