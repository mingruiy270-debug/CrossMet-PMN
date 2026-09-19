# Troubleshooting

- Use Python3.12 and the environment's python -m crossmet_pmn if a launcher is not found. Core scoring needs no optional report packages.
- Install [report] before requesting HTML. A successful scientific run followed by failed rendering is reported as analysis_complete/report_failed; preserve valid tables, correct the report issue and rerun report into a new directory.
- Outputs must be new or empty. Never erase input or old results to bypass this check.
- Wrong schema, references, methods, mapping, sample roles, corrupted gzip or missing sources require input correction. Unknown is not zero. Source profiles need no Lesion; joint profiles do.
- R doctor does not install packages. Use an isolated R library and a Windows R temporary path without spaces. The configured R/bioconductor/platform packages must match the fixed recipe. No automatic expression refit is performed by inspect or prepare.
- Missing labels, empty strict labels and zero hits differ. BRCA formal donor inference remains withheld.
- Keep all report files together. The anonymous server does not anonymize binary files and limits individual file size; download small source/input files and generate large reports locally. Private Release URLs are not sufficient anonymous access.
- Known support is specific Windows/Ubuntu Python3.12 and Windows raw-R scope, not arbitrary systems or GSEs. See THIRD_PARTY.md for permissions separate from computational success.
