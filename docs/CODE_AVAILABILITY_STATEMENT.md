# Code Availability Statement

This file provides manuscript-ready wording for the CrossMet-PMN code release. Use the peer-review version during initial submission and replace it with the post-acceptance version after the repository is public and archived.

## Peer-Review Version

The CrossMet-PMN source code, reproducibility scripts, bundled lightweight reference objects and example Layer 1 workflow are available for peer review through an anonymized read-only repository: `https://anonymous.4open.science/r/CrossMet-PMN-F0F1/README.md`. A frozen review archive containing the same code bundle, manifest and reproducibility documentation is also provided as Supplementary Software (`CrossMet-PMN_code_review.zip`). The repository includes the Layer 1 rank engine (`core/01_Run_Layer1_Pipeline.R`), data-preparation utilities, external-validation adapters, lightweight reference caches and a smoke-test script (`core/_test_verify.R`) that verifies minimal Layer 1 execution, paracrine-gate behavior and external-organ alias handling. Upon acceptance, the repository will be made public on GitHub and archived in Zenodo or OSF with a permanent DOI.

## Post-Acceptance Version

The CrossMet-PMN source code, reproducibility scripts, bundled lightweight reference objects and example Layer 1 workflow are publicly available at `[GITHUB_URL]` under the MIT License. The manuscript-associated release is archived at `[ZENODO_OR_OSF_DOI]` and corresponds to release tag `[RELEASE_TAG]` and commit `[COMMIT_HASH]`. The repository includes the Layer 1 rank engine (`core/01_Run_Layer1_Pipeline.R`), data-preparation utilities, external-validation adapters, lightweight reference caches and a smoke-test script (`core/_test_verify.R`). Large reference resources, raw omics data and final figure source-data tables are not committed to the normal Git history and are provided through original repositories, manuscript supplementary files or versioned source-data archives where permitted.

## Notes for Authors

- Keep the peer-review link anonymous until the journal permits public disclosure.
- Upload `CrossMet-PMN_code_review.zip` as a submission-system backup.
- After acceptance, replace all bracketed placeholders with the public repository URL, release tag, commit hash and Zenodo/OSF DOI.
- Update `CITATION.cff` with the public repository URL and DOI only after the public archive is created.
