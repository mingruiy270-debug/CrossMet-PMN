# Peer-Review Access Plan

This repository is prepared for a two-stage manuscript submission workflow:

1. peer review: private GitHub repository plus anonymized read-only mirror;
2. post-acceptance: public GitHub release plus permanent Zenodo or OSF archive DOI.

## Submission-Time Workflow

### 1. Private GitHub Repository

Create a clean private GitHub repository from this folder. The repository should contain only the files in this release package. Do not include local analysis folders, raw protected data, temporary figure outputs, manuscript review notes or personal account tokens.

Recommended repository name:

```text
CrossMet-PMN
```

Run the smoke test before generating the review link:

```bash
Rscript core/_test_verify.R
```

Expected result:

```text
TOTAL: 6 PASS, 0 FAIL
```

### 2. Anonymous Read-Only Mirror

After the private repository is pushed, create an anonymized read-only mirror using Anonymous GitHub:

```text
https://anonymous.4open.science/
```

Recommended settings:

- use the submission-review branch or tag, not an unstable development branch;
- disable or avoid exposing author identity in repository text;
- keep the mirror read-only for reviewers;
- verify that README links, code files and small bundled reference objects are browsable through the anonymous mirror.

Generated anonymous URL for this review release:

```text
https://anonymous.4open.science/r/CrossMet-PMN-F0F1/README.md
```

Access status:

- command-line unauthenticated request returned HTTP 200;
- manual incognito/private-browser inspection passed;
- README, `core/`, `docs/`, `examples/example_layer1_minimal.R` and `docs/CODE_AVAILABILITY_STATEMENT.md` were confirmed visible.

### 3. Supplementary Software Backup

Upload a frozen archive of this folder to the journal submission system as a backup file, for example:

```text
CrossMet-PMN_code_review.zip
```

This archive is not the primary browsing interface, but it protects against external-link restrictions, anonymous-link downtime or reviewer preference for downloadable material.

## Code Availability Statement for Initial Submission

Use the following wording during peer review:

```text
The CrossMet-PMN source code, reproducibility scripts, bundled lightweight reference objects and example Layer 1 workflow are available for peer review through an anonymized read-only repository: https://anonymous.4open.science/r/CrossMet-PMN-F0F1/README.md. A frozen review archive containing the same code bundle, manifest and reproducibility documentation is provided as Supplementary Software. Upon acceptance, the repository will be made public on GitHub and archived in Zenodo or OSF with a permanent DOI.
```

If the submission system does not allow external links, place the anonymous URL in the confidential comments to the editor and provide the frozen archive as Supplementary Software.

## Post-Acceptance Workflow

After acceptance:

1. make the GitHub repository public;
2. create release `v1.0.0`;
3. link GitHub to Zenodo or OSF and archive the release;
4. update `CITATION.cff`, `docs/SOFTWARE_REPRODUCIBILITY.md` and the manuscript Code Availability statement with:
   - public GitHub URL;
   - release tag;
   - commit hash;
   - Zenodo or OSF DOI.

## Code Availability Statement After Acceptance

Use the following wording after public deposition:

```text
The CrossMet-PMN source code, reproducibility scripts, bundled lightweight reference objects and example Layer 1 workflow are publicly available at [GITHUB_URL] under the MIT License. The manuscript-associated release is archived at [ZENODO_OR_OSF_DOI] and corresponds to release tag [RELEASE_TAG] and commit [COMMIT_HASH].
```
