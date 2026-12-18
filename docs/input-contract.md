# Local inputs and GEO metadata

The joint profile requires both a primary tumour contrast and at least one lesion contrast. Use it for colorectal cancer (CRC). The source profile needs the primary contrast only and supports CRC and pancreatic ductal adenocarcinoma (PDAC). Targets are lung and liver. The [breast example](brca.md) uses a separate, specimen-level lung profile.

## Try a complete analysis

Run these commands from the directory containing `examples/`, with the installed environment active. On Windows you can replace `crossmet` with `& ./.venv/Scripts/python.exe -m crossmet_pmn`. On Linux use `./.venv/bin/crossmet`.

```sh
crossmet prepare --config examples/raw_crc_rma/source/config.json --out inputs/crc
crossmet validate --recipe inputs/crc/recipe.json
crossmet run --recipe inputs/crc/recipe.json --out output/prepared_crc
crossmet report --results output/prepared_crc --out reports/prepared_crc
```

Open `reports/prepared_crc/index.html`. To use the PDAC example, start from `examples/raw_pdac_rma/source/config.json` and choose new output directories. To score the supplied inputs directly, skip `prepare` and use the `recipe.json` in the corresponding example directory.

## Prepare your own files

Use the matching `source/config.json` as a template. Paths refer to files under its directory. Choose a separate output directory. Specify `study_id`, `cancer`, `species`, `profile`, `targets`, `input_kind`, the mapping and completeness criteria, the model, contrasts and `design_review`. The latter identifies who checked the design, what they checked and the evidence used.

- `universe.tsv` identifies every input gene by `source_id`, `candidate_id` (NCBIGene followed by a colon and a numeric ID), `gene` and `mapping_status` (mapped, ambiguous or unmapped). Resolve duplicate identifiers and spreadsheet-converted symbols before analysis.
- `statistics.tsv.gz` supplies `source_id`, `contrast_id`, `statistic`, `estimate`, `estimable` and `reason` for each gene and contrast, including non-estimable rows. Supply a signed `moderated_t` or `CR2_t` statistic across the full gene set. A list of significant genes changes the percentile reference. Supported scales are `log2`, `logCPM`, `author_VST`, `author_RMA_log2`, `log2_author_PLIER_plus1` and `log2_reference_ratio`.
- `samples.tsv` records `sample_id`, `donor_id`, `analysis_unit_id`, `role`, `tissue`, `platform`, `treatment`, `batch`, `replicate_handling`, `include` and `exclusion_reason`. Mark unknown treatment and batch values as `unknown`. Describe how technical replicates were combined.
- `primary` compares primary tumour with normal tissue of origin. Joint profiles also need `lesion_Lung` or `lesion_Liver`, each relative to normal tissue of the corresponding organ. Define `case_role`, `control_role`, `normal_tissue` and `pairing`. CRC and PDAC require at least three identifiable donors per comparison group. Record the model scale, donor handling, design rank, column count and residual degrees of freedom.
- `background/` contains source and organ measurements, reference membership and supporting records. CRC source estimates use 22 malignant epithelial and 11 fibroblast donors. PDAC uses 14 putative malignant epithelial and 9 fibroblast donors. The threshold is 50 cells per donor and lineage. These counts describe the source atlas.
- For a component-based input, supply `components.tsv.gz` and `expression_references.json` instead of statistics. Each gene and organ needs Primary, the applicable Lesion, primary effect, S, a, b, K, their bounds, eligibility and reference identifiers. The records must agree with the selected background.

`prepare` stores the source files, components, `coverage.tsv` and `admission.json`. The coverage table gives gene-level exclusions. Expression percentiles use all jointly estimable genes covered by the selected background before eligibility filtering. Source and organ references retain their original scales.

## Inference and recovery

Optional `formal_context` records contain `candidate_id`, `target`, `contrast_id`, `estimate`, `SE`, `df`, `CI_lower`, `CI_upper`, `source_locator` and `correction_family`. Optional probability fields include `P_two`, `P_up`, `BH` and `BY`. Input validation checks the supplied records. Fitting runs separately through [fit-expression](raw-expression.md).

With `label_set` set to `null`, `evaluation.tsv` contains only its header. CRC and PDAC can use their respective BC1 and PD1 reference sets. If a supplied set contains no strict positives for the selected organ, recall is undefined. This occurs in the PDAC lung example. For PDAC liver, all three positives count in the full denominator, including unmeasured MIF.

## Inspect GEO metadata

```sh
crossmet inspect --gse GSE253429 --out inspections/GSE253429
```

For an existing SOFT or MINiML file, substitute `--metadata path/to/metadata.soft` for `--gse GSE253429`. Inspection retrieves metadata and supplementary file listings only. Check donor identities, sample groups, multi-platform studies and series relationships before defining contrasts.

`inspected` indicates parsed metadata. `needs_design_resolution` identifies outstanding design questions. `validated_for_profile` indicates that the declared inputs meet the profile requirements. `failed` identifies a processing error and `not_supported` marks an unsupported task.
