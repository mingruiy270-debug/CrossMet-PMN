# PDAC：源端任务与评价限制

需要 Python 3.12。请从 [GitHub 仓库](https://github.com/mingruiy270-debug/CrossMet-PMN) 下载并解压源码，或通过 Git 克隆仓库。在包含 `pyproject.toml`、`docs` 和 `examples` 的根目录中运行以下命令。使用已有 wheel 的方法见[安装说明](../README.md#install)。

本教程从论文使用的处理后输入开始。重新拟合 CEL/RMA 的示例另见[输入与结果说明](result-identities.md)。

## Windows PowerShell

```powershell
python -m venv .venv
& ./.venv/Scripts/python.exe -m pip install -c docs/constraints.txt ".[report]"
& ./.venv/Scripts/python.exe -m crossmet_pmn --version
& ./.venv/Scripts/python.exe -m crossmet_pmn validate --recipe examples/frozen_pa1_main/recipe.json
& ./.venv/Scripts/python.exe -m crossmet_pmn run --recipe examples/frozen_pa1_main/recipe.json --out output/pdac62452-main
& ./.venv/Scripts/python.exe -m crossmet_pmn report --results output/pdac62452-main --context examples/report_context/context.json --out reports/pdac62452-main
```

## Linux

```sh
python3.12 -m venv .venv
./.venv/bin/python -m pip install -c docs/constraints.txt ".[report]"
./.venv/bin/crossmet --version
./.venv/bin/crossmet validate --recipe examples/frozen_pa1_main/recipe.json
./.venv/bin/crossmet run --recipe examples/frozen_pa1_main/recipe.json --out output/pdac62452-main
./.venv/bin/crossmet report --results output/pdac62452-main --context examples/report_context/context.json --out reports/pdac62452-main
```

依赖安装可以联网，运行和浏览可离线完成。离线安装前，请将本平台的构建和运行依赖放入 `wheels/`，再为 pip 添加 `--no-index --find-links wheels`。测试使用的依赖版本见 [constraints.txt](constraints.txt)。

## 查看与解释

打开`reports/pdac62452-main/index.html`。默认source_D；肺/肝两场景，257,026条排名、174份档案。没有Lesion输入是合法的源端任务，不提供D1。 搜索覆盖完整候选池；若候选被当前筛选隐藏，可切换完整候选池。点击候选查看评分、证据和来源；方法切换不改变同一事实。

“胞外/分泌支持（E1/E2）”标出可纳入胞外短名单的候选。E1 还具有符合规则的实验相互作用记录。E2 可以保留预测受体或受体未知的候选。两类候选均按排名入选。得分用于排序，条件界描述缺失证据对得分的影响。

评价页同时显示全部、可测和合资格阳性分母。报告只读结果，不重新计算评分；文献外链需要联网。分享报告时复制整个报告目录。重新生成报告需同时保留结果与示例的相对位置。

结果目录必须新建或为空。再次运行时请选择新目录。详见[故障指引](troubleshooting.md)。

肝侧严格支持因子共 3 个，2 个可测，1 个符合胞外资格，前 20 名命中 0 个。MIF 未测，仍计入全部支持因子的分母。肺侧严格支持集为空，召回率为 NA。来源端恶性上皮身份为推定。
