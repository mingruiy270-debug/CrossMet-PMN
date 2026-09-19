# CrossMet-PMN

**Candidate prioritisation & evidence audit · 0.7.0 · Python3.12**

CrossMet-PMN ranks candidate factors in a specified cancer–organ context by integrating expression, source-cell and extracellular/receiver evidence. It exposes component contributions, missing-evidence bounds, source records and limitations. Scores are not PMN probabilities, P values or candidate FDR. Software execution does not establish PMN causality or broad superiority over simpler baselines.

## Install

Download/extract the complete source tree and its examples, or install the matching wheel with the separate examples archive. The anonymous repository can provide source installation without a GitHub account; a private Release link alone is not an anonymous download route.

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

## Choose a result identity

| Recipe directory under examples/ | Purpose | Rankings / dossiers |
|---|---|---:|
| frozen_crc41258 | Frozen CRC author-processed input; lung/liver D1, source_D, S+K |75,012 /69|
| frozen_pa1_main | Frozen PDAC source task; seven methods |257,026 /174|
| frozen_op1_gse6988 | External CRC available-moderated input; thirteen methods |117,715 /876|
| raw_crc_rma | Checkpoint derived from a recorded CRC CEL/RMA fit |75,012 /70|
| raw_pdac_rma | Checkpoint derived from a recorded PDAC CEL/RMA fit |257,026 /174|
| raw_brca_specimen | BRCA specimen-level checkpoint; fixed C1 lung K |86,730 /93|

The first three total449,753 rankings and1,119 dossiers. Methods, repeated runs and checkpoints are not independent studies. Running a checkpoint does not rerun RMA. The raw_recipes directory provides fixed CEL fitting routes; expression fitting never silently replaces the frozen author-processed results. New runs default to no evaluation labels. BRCA has121 specimens, not121 verified independent donors; formal donor inference is withheld. Its19977 fitted genes become12390 integrated genes,7587 lacking background coverage and465 lacking source readouts.

See [catalogue](catalog.tsv), [CRC tutorial](docs/tutorial-crc.md), [PDAC tutorial](docs/tutorial-pdac.md), [raw CEL guide](docs/raw-expression.md), [BRCA scope](docs/brca.md), [input contract](docs/input-contract.md), and [result identities](docs/result-identities.md).

## Interpret outputs

Six outputs are run.json, rankings.tsv.gz, evidence.tsv.gz, dossiers.jsonl.gz, dossier_index.tsv and evaluation.tsv. E1/E2 denotes extracellular/secretion support, not confidence grades or PMN confirmation. Unknown receiver evidence can remain in E2. Conditional score bounds are not confidence intervals. Calculated facts, resource rules, selected reviewed assertions and unreviewed evidence differ; dossier counts are not manual validation counts.

No labels supplied, an explicitly empty strict label set, and zero recovery are different. Unknown genes are not reliable negatives. Applicable labels enter evaluation only, not scoring, qualification or dossier selection. Limited CRC gains, strong baselines, PA1 zero recovery and inconclusive organ association remain in the record. The222 historical context records have separate tasks/units and do not become additional independent validations of a new run. supporting_results contains recorded supporting tables, not a promise that one command reruns every historical simulation.

## Commands and support

`inspect` checks GEO metadata only; `prepare` connects supported local statistics/components to a fixed background; `validate` checks the contract; `run` scores; `report` reads existing results; `audit-inherited` validates format without automatically verifying source tables. `doctor`, `fetch` and `fit-expression` support declared fixed CEL recipes, not arbitrary GSE analysis. Use `python -m crossmet_pmn <command> --help`.

Windows/Python3.12.10 and Ubuntu24.04.3 WSL2/Python3.12.3 are the supported tested configurations. Full CEL chains are Windows R4.5.1/Bioconductor3.22; Linux processed-input support is not Linux CEL support. No macOS or other Python versions are claimed. [Troubleshooting](docs/troubleshooting.md) explains missing dependencies, invalid inputs and failed report generation. See [migration](docs/migration.md) for the earlier eight-module RRA implementation, which remains in Git history and is not this release's default workflow.

## Terms, citation and local verification

Project-owned code is MIT. Third-party data and embedded software retain their own notices: [THIRD_PARTY](THIRD_PARTY.md), [redistribution register](redistribution.tsv). Frozen HPA release identity is unknown; its fixed derived input is supplied rather than substituting today's database. GTExv8 is not the latest/most accurate portal release and no endorsement is implied. No full papers, controlled EGA data or raw CEL/count matrices are bundled.

Use CITATION.cff for the software identity; no published paper DOI is claimed. Local checks: `python tests/smoke.py --examples examples --out smoke_output`; optional full contract tests are described in tests/README.md. A test pass is not biological validation. Remote CI/release success is reported only after an actual run, not inferred from this source tree.
