# Breast cancer specimen-level example

Run `examples/raw_brca_specimen/recipe.json` to score previously fitted GSE42568/GPL570 RMA statistics. The source component uses GSE176078 donor summaries for author-labelled cancer epithelial cells (20 patients) and cancer-associated fibroblasts (18 patients). The lung receptor reference and extracellular eligibility come from the GSE41258 CRC example. The source atlas is supplied as processed measurements.

To fit a new CEL run on Windows, use `raw_recipes/raw_brca_specimen/raw_recipe.json` with `doctor --profile brca`, `fetch` and `fit-expression`, then `prepare`, `run` and `report` as described in the [CEL guide](raw-expression.md). The complete CEL workflow was tested with Windows, R 4.5.1 and Bioconductor 3.22.

The primary contrast compares 104 tumour and 17 non-cancer specimens. Donor independence and pairing remain unresolved. Signed moderated t statistics provide an exploratory ranking. Formal donor-level inference is withheld. Repeated sampling and unrecorded batches may affect the ranks.

Of 19,977 fitted genes, 12,390 enter the fixed background and 7,587 lie outside it. Among the included genes, 465 lack source measurements and retain score bounds. All seven source methods share the same candidate pool and shortlist rules. The main ranking is `source_D`. This example supports only the lung source task. No breast cancer evaluation labels are supplied.
