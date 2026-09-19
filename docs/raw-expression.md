# GEO CEL与R表达分析入口

当前0.7.0支持GSE41258/GPL96（CRC）与GSE62452/GPL6244（PDAC）；另有GSE42568/GPL570的限定BRCA标本探索配方，见[BRCA入口](brca.md)。本页正式CR2/IUT上下文仅指适用CRC/PDAC，BRCA不输出正式推断。原始数据适配与冻结研究结果复现不同，参见[result identities](result-identities.md)。

## 环境与文件

Python3.12运行评分和报告；Windows R4.5.x配Bioconductor3.22完成CEL/RMA、limma和CR2。R依赖使用单独的库；已有的Python功能无需安装R。原始配方、CEL和Python安装包分开，不将原始数据塞入wheel。

R入口支持`--r-library`与`--r-temp`，也可分别设置`CROSSMET_R_LIBRARY`和`CROSSMET_R_TEMP`。未设置时使用当前目录的`.Rlibrary`与同级`tmp`。Windows R临时路径不能含空格；选择自己的数据盘目录。入口会按实际Windows架构补齐子进程缺失的PROCESSOR_ARCHITECTURE，避免部分R依赖在退出时因空值崩溃。设置仅影响本次子进程，不修改系统语言、环境变量或其他R库。

在新Python环境安装本地wheel及报告依赖。R依赖安装脚本随包提供：

```powershell
$Python = '.\.venv\Scripts\python.exe'
$Rscript = 'C:\Program Files\R\R-4.5.1\bin\Rscript.exe'
$RWorkspace = 'E:\crossmet-r'
$RTemp = 'E:\crossmet-r-temp'
New-Item -ItemType Directory -Force $RWorkspace, $RTemp | Out-Null
$env:TEMP = $RTemp
$env:TMP = $RTemp
$env:TMPDIR = $RTemp
$env:LC_CTYPE = 'English_United States.utf8'
Remove-Item Env:LC_ALL -ErrorAction SilentlyContinue
$InstallScript = & $Python -c "from crossmet_pmn.raw_expression import ASSETS; print(ASSETS/'install.R')"
& $Rscript --vanilla $InstallScript $RWorkspace
```

路径为使用者自选示例，不是固定作者路径。安装需要网络；`doctor`只检查、不自动安装。项目本身不提交CRAN或Bioconductor，下载这些仓库的依赖不等于发布本项目。

## 从CEL到可读报告

以下在放有配方与输出父目录的位置执行，`$RWorkspace`等沿用上文：

```powershell
& $Python -m crossmet_pmn doctor --rscript $Rscript --r-library "$RWorkspace\.Rlibrary" --r-temp $RTemp
& $Python -m crossmet_pmn fetch --config '.\raw_recipes\raw_crc_rma\raw_recipe.json' --out '.\raw_data\crc'
& $Python -m crossmet_pmn fit-expression --config '.\raw_recipes\raw_crc_rma\raw_recipe.json' --raw '.\raw_data\crc' --rscript $Rscript --r-library "$RWorkspace\.Rlibrary" --r-temp $RTemp --out '.\expression\crc'
& $Python -m crossmet_pmn prepare --config '.\expression\crc\intake_config.json' --out '.\inputs\crc'
& $Python -m crossmet_pmn run --recipe '.\inputs\crc\recipe.json' --out '.\results\crc'
& $Python -m crossmet_pmn report --results '.\results\crc' --out '.\reports\crc'
```

PDAC将配方换为`raw_recipes/raw_pdac_rma`并使用独立输出目录。`fetch`仅下载纳入的官方CEL，已有有效文件会被核对并复用；损坏文件保留一份`.damaged`，允许重下。压缩完整性和CEL读取不等于验证生物学设计。已有本地CEL可直接用于`fit-expression`。

`fit-expression`不联网，输出必须新建或为空；R失败时`fit.json`为failed，不产生可用接入配置。R进程没有任意运行时长限制。下载有连接超时和有限重试，失败列表可重试。计算期间查看`fit.json`、`R_execution.txt`；文件下载查看`fetch.json`、`downloads.tsv`。

## 科学定义和结果身份

- CRC固定affy RMA；PDAC固定oligo RMA/core。只在各自研究的纳入阵列内归一化，不拼接研究，不自动ComBat。
- 冻结探针映射按唯一NCBIGene汇总；供者、组织、技术重复规则在arrays.tsv中可追溯。先拟合完整合法表达宇宙，再连接S/K背景。
- 排名输入为moderated t；正式推断为单独的CR2/Satterthwaite结果与明确的检验族。Score不是P值/FDR，条件界不是置信区间。
- 新RMA与旧作者PLIER/RMA加批次处理不同，排名可变化。原始数据运行不覆盖已验收论文主表，也不自动成为新的外部性能证据。
- `expression_formal.tsv.gz`保留完整表达检验族，`formal_context.tsv.gz`仅投影可用于整合候选的结果；校正值不在缩小背景中重算。
- 新场景默认无标签、无继承人工事实。PA1原有MIF未测等结论仅属于原配方；本次原始输入的测量情况应读取本次覆盖表，不能自动复制。
- `upstream_model_refitted`说明上游R实际拟合的记录；prepare本身不重新拟合，也不独立重做原始数据审计。

## 关键输出与失败处理

表达目录保存阵列质量、探针/基因覆盖、表达矩阵、模型设计与对比、完整统计、正式推断、适用IUT、模型对象及运行环境。它们是后续复核所需记录，不是每一步检查点。

缺R、缺包、错误CEL类型、损坏gzip、重复映射、样本/供者未知、缺正常组或设计不可识别时停止。不要通过改名、填零、绕过供者关系或换成DEG列表消除错误。统计离群提示只供核查，不自动删除样本。环境和预处理支持范围以实际测试记录为准，不能将Windows完整R链扩称所有系统已通过。

已提供经过材料清查的固定派生示例，见随附资源登记；原始CEL按官方配方获取。历史local_only字段不替代当前材料处置。
