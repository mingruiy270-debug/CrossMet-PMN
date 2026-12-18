# Troubleshooting

- **Wrong Python version or missing command.** Use Python 3.12 and run `python -m crossmet_pmn --version` with the same interpreter you used for installation.
- **Missing report packages.** From the repository root, run `python -m pip install -c docs/constraints.txt ".[report]"`. If the run completed but rendering failed, keep the scientific tables and use `report` with a new destination.
- **Missing examples.** The wheel contains the program. Download the [example archive](https://github.com/mingruiy270-debug/CrossMet-PMN/releases/download/v0.7.3/crossmet_pmn-0.7.3-examples.zip) or use the repository checkout. Keep the entire directory structure when extracting it.
- **Output already exists.** Choose a fresh directory for each run or report. Keep the original inputs and previous results.
- **Invalid input.** Check schema, references, method, mappings, sample roles and source records against the [input guide](input-contract.md). Only a joint profile requires the lesion contrast.
- **R setup.** Use an isolated R library and a Windows temporary path without spaces. Check the version, platform and packages with `doctor` before using a [CEL recipe](raw-expression.md).
- **Missing evaluation.** A run without labels has an empty evaluation table. PDAC lung has an empty strict reference set and undefined recall. PDAC liver has a non-empty reference set and zero hits at 20 eligible candidates.
- **Broken report links.** Extract the full report ZIP and open its top-level `index.html`. To move a report, copy its whole directory. Publication links require internet access.
