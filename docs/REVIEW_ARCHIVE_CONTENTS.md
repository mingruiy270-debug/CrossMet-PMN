# Review Archive Contents

The submission backup archive should contain this public-ready repository snapshot.

## Included

- `README.md`
- `LICENSE`
- `CITATION.cff`
- `DESCRIPTION`
- `.gitignore`
- `core/`
- `core/data/` lightweight reference caches
- `docs/`
- `examples/`
- `reproducibility/`
- `data/README.md`
- `external/README.md`
- `results/.gitkeep`

## Excluded

- raw protected or accession-controlled omics data;
- full GTEx and full NicheNet large matrices;
- local figure outputs;
- local manuscript review notes;
- local absolute paths or user-specific configuration files;
- temporary diagnostics, `.RData`, `.Rhistory`, IDE folders and logs.

## Reviewer Entry Points

1. Read `README.md`.
2. Run `Rscript core/_test_verify.R`.
3. Inspect `examples/example_layer1_minimal.R`.
4. Review release boundaries in `docs/DATA_AVAILABILITY.md`.
5. Review reproducibility details in `docs/SOFTWARE_REPRODUCIBILITY.md`.
