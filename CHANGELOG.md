# Changelog

## 0.7.3 — 2026-12-18

- Added the CrossMet-PMN logo to the report home, navigation, browser tab and repository.
- Grouped the six reports by expression input and added an English and Chinese study selector that preserves the selected language when opening a report.
- Kept the ranking, evidence, evaluation and dossier data unchanged.

## 0.7.2 — 2026-12-18

- Corrected the GSE41258 configuration paths to the packaged components and evidence files.
- Linked supplementary records by ID and distinguished study identifiers from downloadable files.
- Added a check that the GSE41258 configuration agrees with its recipe.

## 0.7.1 — 2026-12-18

- Enabled standalone wheel installation with the example archive and its dependency constraints.
- Updated the offline reports and documentation. The evaluation table distinguishes an empty reference set from a measured zero.
- Included the breast array annotation package and edgeR in the R dependency installer.
- Kept the 0.7.0 scoring algorithms, inputs and numerical results.

## Study resources

The repository provides direct installation and report links, the paper’s resource provenance (Table S1a), and the distinction between binding evidence and receiver scoring decisions (Table S1d). The software and numerical examples correspond to v0.7.0.

## 0.7.0 — 2026-09-19

- Introduced the Python 3.12 command line, offline reports and R workflows for three fixed CEL studies.
- Added six examples covering processed research inputs and previously fitted expression statistics.
- Documented the joint and source rankings, extracellular eligibility, missing-evidence bounds, ties and support-set coverage.
- See [migration](docs/migration.md) for the earlier RRA workflow.
