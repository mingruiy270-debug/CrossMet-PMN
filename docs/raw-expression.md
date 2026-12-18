# Fit expression models from GEO CEL files

Use this workflow to process raw arrays. To start with the supplied RMA statistics, run the corresponding example recipe directly. Only the raw workflow needs R.

| Study | Platform | Preprocessing | Comparison |
|---|---|---|---|
| GSE41258 | GPL96 | affy RMA | CRC primary tumour and lung/liver lesions against their respective normal tissues |
| GSE62452 | GPL6244 | oligo RMA, core | PDAC primary tumour against normal pancreas |
| GSE42568 | GPL570 | affy RMA | [Breast tumour against non-cancer specimens](brca.md) |

## Install the R dependencies

The raw workflow was tested on Windows with R 4.5.1 and Bioconductor 3.22. Start in the directory containing `raw_recipes/` after installing CrossMet-PMN with the report extra. Choose a writable directory without spaces for the R workspace. Update the Rscript path to match your installation.

```powershell
$Python = '.\.venv\Scripts\python.exe'
$Rscript = 'C:\Program Files\R\R-4.5.1\bin\Rscript.exe'
$RWorkspace = Join-Path $PWD 'crossmet-r'
$RTemp = Join-Path $RWorkspace 'tmp'
if ($RTemp.Contains(' ')) { throw 'Set $RWorkspace to a writable path without spaces.' }
New-Item -ItemType Directory -Force -Path $RTemp | Out-Null
$env:TEMP = $RTemp
$env:TMP = $RTemp
$env:TMPDIR = $RTemp
$InstallScript = & $Python -c "from crossmet_pmn.raw_expression import ASSETS; print(ASSETS/'install.R')"
& $Rscript --vanilla $InstallScript $RWorkspace
& $Python -m crossmet_pmn doctor --rscript $Rscript --r-library "$RWorkspace\.Rlibrary" --r-temp $RTemp
& $Python -m crossmet_pmn doctor --profile brca --rscript $Rscript --r-library "$RWorkspace\.Rlibrary" --r-temp $RTemp
```

Installation downloads packages into `.Rlibrary`. The first check covers CRC and PDAC. The breast check includes `hgu133plus2cdf` and `edgeR`. Resolve missing dependencies before downloading arrays.

## Run the CRC example

Keep the same PowerShell session. The default output paths below differ from the processed-input tutorial.

```powershell
$Recipe = 'raw_recipes/raw_crc_rma/raw_recipe.json'
& $Python -m crossmet_pmn fetch --config $Recipe --out raw_data/crc
& $Python -m crossmet_pmn fit-expression --config $Recipe --raw raw_data/crc --rscript $Rscript --r-library "$RWorkspace\.Rlibrary" --r-temp $RTemp --out expression/crc
& $Python -m crossmet_pmn prepare --config expression/crc/intake_config.json --out inputs/cel_crc
& $Python -m crossmet_pmn validate --recipe inputs/cel_crc/recipe.json
& $Python -m crossmet_pmn run --recipe inputs/cel_crc/recipe.json --out output/cel_crc
& $Python -m crossmet_pmn report --results output/cel_crc --out reports/cel_crc
```

Open `reports/cel_crc/index.html`. For PDAC use `raw_recipes/raw_pdac_rma/raw_recipe.json`. For breast cancer use `raw_recipes/raw_brca_specimen/raw_recipe.json`. Give each study its own paths throughout the commands.

`fetch` reuses valid files and lists downloads in `downloads.tsv` and `fetch.json`. If all files are available locally, pass their directory directly to `fit-expression`. Fitting runs offline. Follow progress in `fit.json` and `R_execution.txt`. If fitting fails, check the CEL platform, sample identities, mapping and model design before retrying in a new directory.

## Interpret the fitted results

Within each study, the workflow normalises the included arrays and averages uniquely mapped probes by NCBI Gene ID on the log2 scale. See `arrays.tsv` for sample roles and replicates. Signed moderated t statistics determine expression percentiles. Source and receptor evidence enter the ranking after fitting. A fresh RMA fit can yield different rankings from the author-processed data.

In CRC and PDAC, `expression_formal.tsv.gz` covers the full expression test family. `formal_context.tsv.gz` carries the corresponding results for genes in the integrated background, preserving the original correction. The CRC joint analysis also reports intersection–union tests. The breast workflow provides exploratory specimen-level rankings because donor independence is unknown. New fits start without evaluation labels.
