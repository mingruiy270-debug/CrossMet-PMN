# CrossMet-PMN

**Candidate prioritisation & evidence audit · 0.7.0 · Python 3.12**

CrossMet-PMN ranks genes encoding potential extracellular source proteins for a specified cancer and target organ. The joint ranking combines primary and lesion expression with source-cell and receptor evidence. The source ranking uses the primary contrast when lesion measurements are unavailable. Each dossier shows the component scores, receptor assumptions and source records.

## Install

Extract the source tree and examples into the same directory. The source installation below works from the anonymous review copy. If installing from a wheel, place the matching wheel in `dist/` and extract the examples alongside it.

Windows PowerShell, from the extracted root:

```powershell
python -m venv .venv
& ./.venv/Scripts/python.exe -m pip install -c docs/constraints.txt ".[report]"
& ./.venv/Scripts/python.exe -m crossmet_pmn --version
& ./.venv/Scripts/python.exe -m crossmet_pmn validate --recipe examples/frozen_crc41258/recipe.json
& ./.venv/Scripts/python.exe -m crossmet_pmn run --recipe examples/frozen_crc41258/recipe.json --out output/crc
& ./.venv/Scripts/python.exe -m crossmet_pmn report --results output/crc --context examples/report_context/context.json --out reports/crc
```

Linux uses `python3 -m venv .venv` and `./.venv/bin/python` for each module command. To install a wheel instead of source, replace `.[report]` with `./dist/crossmet_pmn-0.7.0-py3-none-any.whl[report]`. Core-only installation omits `[report]` and needs no third-party runtime dependency. Dependency installation may use the network; normal scoring and report browsing are offline. Open `reports/crc/index.html` locally. Move the whole report directory to retain sources.

## Choose an example

| Recipe directory under examples/ | Purpose | Rankings / dossiers |
|---|---|---:|
| frozen_crc41258 | Frozen CRC author-processed input; lung/liver D1, source_D, S+K |75,012 /69|
| frozen_pa1_main | Frozen PDAC source task; seven methods |257,026 /174|
| frozen_op1_gse6988 | External CRC available-moderated input; thirteen methods |117,715 /876|
| raw_crc_rma | Checkpoint derived from a recorded CRC CEL/RMA fit |75,012 /70|
| raw_pdac_rma | Checkpoint derived from a recorded PDAC CEL/RMA fit |257,026 /174|
| raw_brca_specimen | BRCA specimen-level checkpoint; fixed C1 lung K |86,730 /93|

The three processed-input examples produce 449,753 rankings and 1,119 dossiers. The three CEL-derived examples start from previously fitted expression statistics. To fit expression from raw arrays, use a supported recipe in `raw_recipes/`. The breast example uses 121 specimens with uncertain donor independence. Of 19,977 fitted genes, 12,390 enter the fixed lung background and 7,587 fall outside it. Among the included genes, 465 lack source measurements.

See [catalogue](catalog.tsv), [CRC tutorial](docs/tutorial-crc.md), [PDAC tutorial](docs/tutorial-pdac.md), [raw CEL guide](docs/raw-expression.md), [BRCA scope](docs/brca.md), [input contract](docs/input-contract.md), and [result identities](docs/result-identities.md).

## Interpret outputs

`rankings.tsv.gz` gives the score and ranks for each gene. E1 and E2 genes qualify for extracellular selection; their ranks determine which fill the requested places. `evidence.tsv.gz` and `dossiers.jsonl.gz` record the measurements and molecular claims behind a rank. The bounds show how missing measurements could change the score. For a concrete example, see [how binding evidence and receiver selection are recorded](docs/result-identities.md#receiver-selection-and-binding-evidence). `run.json` identifies the run and `dossier_index.tsv` locates individual records.

`evaluation.tsv` counts previously supported factors in a shortlist when applicable labels are supplied. The PDAC liver example retrieved zero strict factors among 20 eligible candidates. The PDAC lung reference set contains no strict factors, so recall is undefined. A new run without labels has no evaluation rows. [Recorded comparisons](supporting_results/README.md) document the external CRC results and the separate source and recurrence analyses.

## Commands and support

`inspect` checks GEO metadata only; `prepare` connects supported local statistics/components to a fixed background; `validate` checks the contract; `run` scores; `report` reads existing results; `audit-inherited` validates format without automatically verifying source tables. `doctor`, `fetch` and `fit-expression` support declared fixed CEL recipes, not arbitrary GSE analysis. Use `python -m crossmet_pmn <command> --help`.

Processed-input scoring and reporting were tested with Python 3.12.10 on Windows and Python 3.12.3 on Ubuntu 24.04.3 (WSL2). Raw CEL fitting was tested on Windows with R 4.5.1 and Bioconductor 3.22. See [troubleshooting](docs/troubleshooting.md) or the [migration guide](docs/migration.md) for users of the RRA workflow.

## Terms, citation and local verification

Project code is licensed under MIT. Third-party materials retain their own conditions; see the [notices](THIRD_PARTY.md) and [redistribution register](redistribution.tsv). The examples use GTEx v8 and a dated HPA-derived input whose precise upstream release is unknown. Obtain underlying raw datasets from their source repositories.

Software citation metadata are in `CITATION.cff`. To check a local installation, run `python tests/smoke.py --examples examples --out smoke_output`. [Test instructions](tests/README.md) describe the additional contract checks.
