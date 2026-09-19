# BRCA: bounded specimen-level example

Use examples/raw_brca_specimen/recipe.json for the processed checkpoint. It preserves a previously fitted GSE42568/GPL570 RMA input and GSE176078 author Cancer Epithelial/CAFs donor-aggregate S, with frozen C1 lung K. Running this recipe does not refit CEL or reprocess the single-cell matrix. The public processed GSE176078 source is referenced; controlled EGA reads and original count matrix are not bundled.

For a new CEL run, use raw_recipes/raw_brca_specimen/raw_recipe.json with doctor --profile brca, fetch and fit-expression, then prepare/run/report as in raw-expression.md. This uses the supplied fixed source background; it does not reconstruct the source atlas. Windows R4.5.1/Bioconductor3.22 is the tested full-CEL platform.

Only BRCA/source/Lung is allowed. Unknown donor IDs stayNA:121 are specimens, not independently verified donors. Pairing is unknown. Signed moderated t is a working-model ranking statistic only; CR2, P/FDR, confidence intervals and IUT are not exported as formal results. No BC1/PD1 breast labels, D1, joint profile or Liver are allowed. Potential repeated sampling or unrecorded batches can affect ranking even though inferential P values are withheld.

The complete expression universe is19977, integrated universe12390;7587 lack fixed background coverage,465 integrated genes lack source readout. Frozen E1/E2 is resource qualification, not breast PMN validation. Seven source methods share the pool/budgets, and source_D is the primary display. No labels means not evaluated, not zero hits.
