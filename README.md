<h1><img src="src/crossmet_pmn/report_assets/logo.svg" width="48" height="48" align="absmiddle" alt=""> CrossMet-PMN</h1>

**Candidate prioritisation and evidence audit · v0.7.3 · Python 3.12**

[Download v0.7.3](https://github.com/mingruiy270-debug/CrossMet-PMN/releases/tag/v0.7.3) · [Study results](supporting_results/README.md) · [Receiver decisions](supporting_results/receiver_adjudications.tsv) · [Citation](CITATION.cff)

CrossMet-PMN ranks genes encoding potential extracellular source proteins for a specified cancer and target organ. The joint ranking combines primary and lesion expression with source-cell and receptor evidence. The source ranking uses the primary contrast alone for its expression component and can also be used when lesion data are unavailable. Each dossier shows the component scores, receptor assumptions and source records.

## Paper and software

**CrossMet-PMN: interpretable evidence integration and auditing for extracellular candidate prioritisation in metastatic organ contexts** has been accepted by *BioData Mining*. The paper used [v0.7.0](https://github.com/mingruiy270-debug/CrossMet-PMN/releases/tag/v0.7.0). Version 0.7.3 uses the same scoring rules and numerical inputs. The offline reports group the six examples by expression input. Choose a study, then select an organ to explore its rankings.

**Browse without installing.** Download [the offline reports](https://github.com/mingruiy270-debug/CrossMet-PMN/releases/download/v0.7.3/crossmet_pmn-0.7.3-reports.zip), extract the entire ZIP and open `index.html`. Under **Study analyses**, open GSE41258, select Lung and search for MXRA5. Its 14 receptor units include AGER and AXL as network predictions. The lung measurements enter the score, while the cited study left binding to both receptors untested. See [Table S1d and the scoring rule](docs/result-identities.md#receiver-selection-and-binding-evidence).

## Install

Use Python 3.12. On Windows, check `python --version` before creating the environment. If your default version differs, use `py -3.12 -m venv .venv` instead. [Download the repository ZIP](https://github.com/mingruiy270-debug/CrossMet-PMN/archive/refs/heads/main.zip) or clone the repository. It includes the six example inputs, installation constraints and tests. Run the commands from the directory containing `pyproject.toml`.

```sh
git clone https://github.com/mingruiy270-debug/CrossMet-PMN.git
cd CrossMet-PMN
```

### Windows PowerShell

```powershell
python -m venv .venv
& ./.venv/Scripts/python.exe -m pip install -c docs/constraints.txt ".[report]"
& ./.venv/Scripts/python.exe -m crossmet_pmn --version
& ./.venv/Scripts/python.exe -m crossmet_pmn validate --recipe examples/frozen_crc41258/recipe.json
& ./.venv/Scripts/python.exe -m crossmet_pmn run --recipe examples/frozen_crc41258/recipe.json --out output/crc
& ./.venv/Scripts/python.exe -m crossmet_pmn report --results output/crc --context examples/report_context/context.json --out reports/crc
```

### Linux

```sh
python3.12 -m venv .venv
./.venv/bin/python -m pip install -c docs/constraints.txt ".[report]"
./.venv/bin/crossmet --version
./.venv/bin/crossmet validate --recipe examples/frozen_crc41258/recipe.json
./.venv/bin/crossmet run --recipe examples/frozen_crc41258/recipe.json --out output/crc
./.venv/bin/crossmet report --results output/crc --context examples/report_context/context.json --out reports/crc
```

Open `reports/crc/index.html` locally. Keep the report directory intact when moving it. Use a fresh output directory for every run. The core installation (`.` without the report extra) uses only the Python standard library. Dependency installation can require internet access. Scoring and browsing the saved reports work offline.

### Install from the wheel instead of source
 Download the [wheel](https://github.com/mingruiy270-debug/CrossMet-PMN/releases/download/v0.7.3/crossmet_pmn-0.7.3-py3-none-any.whl) and the [example ZIP](https://github.com/mingruiy270-debug/CrossMet-PMN/releases/download/v0.7.3/crossmet_pmn-0.7.3-examples.zip). Extract the ZIP and put the wheel in the directory containing `examples/` and `docs/`. Open a terminal there and use the commands for your system.

**Windows PowerShell**

```powershell
python -m venv .venv
& ./.venv/Scripts/python.exe -m pip install -c docs/constraints.txt "./crossmet_pmn-0.7.3-py3-none-any.whl[report]"
```

**Linux**

```sh
python3.12 -m venv .venv
./.venv/bin/python -m pip install -c docs/constraints.txt "./crossmet_pmn-0.7.3-py3-none-any.whl[report]"
```

Continue with `--version`, `validate`, `run` and `report` in the platform instructions above. The wheel and Python source distribution contain the program. The example ZIP supplies the data, raw recipes and [dependency constraints](docs/constraints.txt).

## Choose an example

| Recipe directory under examples/ | Purpose | Rankings / dossiers |
|---|---|---:|
| frozen_crc41258 | GSE41258 author-processed CRC, lung and liver (D1, source_D, S+K) |75,012 /69|
| frozen_pa1_main | GSE62452 PDAC source ranking, seven methods |257,026 /174|
| frozen_op1_gse6988 | GSE6988 CRC liver, 13 methods with moderated statistics |117,715 /876|
| raw_crc_rma | CRC expression statistics from CEL/RMA |75,012 /70|
| raw_pdac_rma | PDAC expression statistics from CEL/RMA |257,026 /174|
| raw_brca_specimen | GSE42568 breast specimens, GSE176078 source and fixed CRC lung background |86,730 /93|

The three processed-input examples produce 449,753 ranking records, 1,119 candidate dossiers and 264 evaluation records. In the external CRC–liver comparison at 20 eligible candidates, the source ranking retrieved TIMP1 and VEGFA in GSE6988. The joint and source-plus-knowledge rankings each retrieved TIMP1. In GSE14297 all three retrieved TIMP1, whose discovery also used that cohort. [The recorded comparisons](supporting_results/README.md) cover both cohorts.

The three CEL-derived examples start from previously fitted expression statistics. To fit expression from raw arrays, use a supported recipe in `raw_recipes/`. The breast example uses 121 specimens with uncertain donor independence. Of 19,977 fitted genes, 12,390 enter the fixed lung background and 7,587 fall outside it. Among the included genes, 465 lack source measurements.

See [catalogue](catalog.tsv), [CRC tutorial](docs/tutorial-crc.md), [PDAC tutorial](docs/tutorial-pdac.md), [raw CEL guide](docs/raw-expression.md), [BRCA scope](docs/brca.md), [input contract](docs/input-contract.md), and [result identities](docs/result-identities.md).

## Interpret outputs

`rankings.tsv.gz` gives the score and ranks for each gene. E1 and E2 genes qualify for extracellular selection. E1 requires a qualifying extracellular annotation and an accepted experimental interaction record. E2 includes annotated candidates without that record, even when their receptors are unknown. Rank determines which eligible genes fill the shortlist. `evidence.tsv.gz` and `dossiers.jsonl.gz` record the measurements and molecular claims behind a rank. The bounds show how missing measurements could change the score. For a concrete example, see [how binding evidence and receiver selection are recorded](docs/result-identities.md#receiver-selection-and-binding-evidence). `run.json` identifies the run and `dossier_index.tsv` locates individual records.

`evaluation.tsv` counts previously supported factors in a shortlist when applicable labels are supplied. The PDAC liver example retrieved zero strict factors among 20 eligible candidates. The PDAC lung reference set contains no strict factors, so recall is undefined. A new run without labels has no evaluation rows. [Recorded comparisons](supporting_results/README.md) document the external CRC results and the separate source and recurrence analyses.

## Commands and support

Use `inspect` to check GEO metadata and `prepare` to connect local expression statistics to a fixed background. Run `validate` before scoring with `run`. The `report` command reads existing results. Use `audit-inherited` for format validation. For the three supported CEL studies, `doctor` checks R dependencies, `fetch` retrieves the specified files and `fit-expression` fits the expression models. Use `--help` after any command to see its options.

Processed-input scoring and reporting were tested with Python 3.12.10 on Windows and Python 3.12.3 on Ubuntu 24.04.3 (WSL2). Raw CEL fitting was tested on Windows with R 4.5.1 and Bioconductor 3.22. See [troubleshooting](docs/troubleshooting.md) or the [migration guide](docs/migration.md) for users of the RRA workflow.

## Terms, citation and local verification

The [MIT licence](LICENSE) covers project code. The [third-party notices](THIRD_PARTY.md) and [redistribution register](redistribution.tsv) describe the terms for the supplied data, resources and reports. The examples use GTEx v8 and a dated HPA-derived input whose precise upstream release is unknown. Obtain underlying raw datasets from their source repositories.

Use [CITATION.cff](CITATION.cff) for the software reference. To verify the installation, use a fresh output directory and the same Python environment.

**Windows PowerShell**

```powershell
& ./.venv/Scripts/python.exe tests/smoke.py --examples examples --out smoke_output --report
```

**Linux**

```sh
./.venv/bin/python tests/smoke.py --examples examples --out smoke_output --report
```

[More tests](tests/README.md) cover input validation and failure handling.
