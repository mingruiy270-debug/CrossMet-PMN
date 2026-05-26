# Software, Code Availability and Reproducibility

This document records the reproducibility policy for the CrossMet-PMN code release. During peer review, use an anonymized read-only repository link and a frozen supplementary software archive. After acceptance, replace bracketed placeholders with the final public repository and archive identifiers.

## Code Availability

During peer review, the CrossMet-PMN Layer 1 source code will be available through:

- Anonymized read-only repository: `https://anonymous.4open.science/r/CrossMet-PMN-F0F1/README.md`
- Frozen review archive: `CrossMet-PMN_code_review.zip`

After acceptance, the final public code will be made available at:

- GitHub repository: `[GITHUB_URL]`
- Release tag: `[RELEASE_TAG]`
- Commit hash: `[COMMIT_HASH]`
- Archived release DOI: `[ZENODO_OR_OSF_DOI]`

The public-ready code package contains the Layer 1 rank engine, data-preparation utilities, external-validation adapter, lightweight reference caches and a smoke-test script. The main function is `run_CrossMet_Layer1()` in `core/01_Run_Layer1_Pipeline.R`.

## Environment

The final analysis environment should be reported as:

- Operating system: `[OS_AND_VERSION]`
- R version: `[R_VERSION]`
- Python version, if used for figure generation or spatial rendering: `[PYTHON_VERSION_OR_NOT_APPLICABLE]`
- Package versions: recorded in `reproducibility/sessionInfo.txt`
- Optional lock file: `renv.lock` or `environment.yml`, if available

Run:

```r
source("reproducibility/sessionInfo_template.R")
```

to export `reproducibility/sessionInfo.txt`.

## Reproducibility Boundary

The GitHub repository is designed to reproduce the Layer 1 candidate-prioritization workflow and to document the interfaces used by the Layer 2 analyses. Lightweight derived reference caches are included under `core/data/`. Large reference resources, raw omics data and final manuscript source-data tables should be provided through accessioned public repositories, the original data providers, or a versioned manuscript archive.

The scripted main-figure panels should be distributed with:

- the plotting scripts,
- the exact source-data CSV files,
- PNG previews,
- vector PDF outputs,
- and a manifest linking every plotted panel to its source table.

For the locked manuscript version, Fig. 2C, Fig. 3C, Fig. 3F and Supplementary Table 4 must use the same frozen Layer 1 ranking source-data release.

## Quality-Control Checks

The core release includes a smoke test:

```bash
Rscript core/_test_verify.R
```

This test confirms that a minimal DEG table can be scored, that the paracrine gate is applied, and that external target-organ aliases are accepted. Full manuscript reproduction additionally requires the frozen source-data tables and figure scripts associated with the accepted figure set.
