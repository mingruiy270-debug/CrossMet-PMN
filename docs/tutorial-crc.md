# CRC：从安装到候选证据浏览

需要 Python 3.12。请从 [GitHub 仓库](https://github.com/mingruiy270-debug/CrossMet-PMN) 下载并解压源码，或通过 Git 克隆仓库。在包含 `pyproject.toml`、`docs` 和 `examples` 的根目录中运行以下命令。使用已有 wheel 的方法见[安装说明](../README.md#install)。

本教程从论文使用的处理后输入开始。重新拟合 CEL/RMA 的示例另见[输入与结果说明](result-identities.md)。

## Windows PowerShell

```powershell
python -m venv .venv
& ./.venv/Scripts/python.exe -m pip install -c docs/constraints.txt ".[report]"
& ./.venv/Scripts/python.exe -m crossmet_pmn --version
& ./.venv/Scripts/python.exe -m crossmet_pmn validate --recipe examples/frozen_crc41258/recipe.json
& ./.venv/Scripts/python.exe -m crossmet_pmn run --recipe examples/frozen_crc41258/recipe.json --out output/crc41258
& ./.venv/Scripts/python.exe -m crossmet_pmn report --results output/crc41258 --context examples/report_context/context.json --out reports/crc41258
```

## Linux

```sh
python3.12 -m venv .venv
./.venv/bin/python -m pip install -c docs/constraints.txt ".[report]"
./.venv/bin/crossmet --version
./.venv/bin/crossmet validate --recipe examples/frozen_crc41258/recipe.json
./.venv/bin/crossmet run --recipe examples/frozen_crc41258/recipe.json --out output/crc41258
./.venv/bin/crossmet report --results output/crc41258 --context examples/report_context/context.json --out reports/crc41258
```

依赖安装可以联网，运行和浏览可离线完成。离线安装前，请将本平台的构建和运行依赖放入 `wheels/`，再为 pip 添加 `--no-index --find-links wheels`。测试使用的依赖版本见 [constraints.txt](constraints.txt)。

## 查看与解释

打开`reports/crc41258/index.html`。默认D1；肺/肝两场景，75,012条排名、69份档案。 搜索覆盖完整候选池；若候选被当前筛选隐藏，可切换完整候选池。点击候选查看评分、证据和来源；方法切换不改变同一事实。

“胞外/分泌支持（E1/E2）”标出可纳入胞外短名单的候选。E1 还具有符合规则的实验相互作用记录。E2 可以保留预测受体或受体未知的候选。两类候选均按排名入选。得分用于排序，条件界描述缺失证据对得分的影响。

评价页同时显示全部、可测和合资格阳性分母。报告只读结果，不重新计算评分；文献外链需要联网。分享报告时复制整个报告目录。重新生成报告需同时保留结果与示例的相对位置。

结果目录必须新建或为空。再次运行时请选择新目录。详见[故障指引](troubleshooting.md)。

搜索 MXRA5 可查看其 14 个受体单元中的 AGER 和 AXL。两者作为网络先验进入受体表达均值，所引牙髓研究没有检验结合。在 CRC 肺联合排序中，MXRA5 属于 E2，合资格名次为 53，未进入前 20。GDF15 则按有实验依据的 GFRAL/RET 系统计一个单元，ERBB2 在此配置中排除。具体字段见[受体选择与结合证据](result-identities.md#receiver-selection-and-binding-evidence)。
