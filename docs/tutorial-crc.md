# CRC：从安装到候选证据浏览

需要Python 3.12。以下命令从您自选的新目录执行；先将本地wheel放入dist，将真实示例包解压为examples。材料范围及署名条件见随附THIRD_PARTY和redistribution登记；下载可用性以实际发行入口为准。

本教程复现冻结研究输入；与CEL/RMA新运行是不同身份，参见[result identities](result-identities.md)。

## Windows PowerShell

```powershell
python -m venv .venv
& ./.venv/Scripts/python.exe -m pip install -c docs/constraints.txt "./dist/crossmet_pmn-0.7.0-py3-none-any.whl[report]"
& ./.venv/Scripts/python.exe -m crossmet_pmn --version
& ./.venv/Scripts/python.exe -m crossmet_pmn validate --recipe examples/frozen_crc41258/recipe.json
& ./.venv/Scripts/python.exe -m crossmet_pmn run --recipe examples/frozen_crc41258/recipe.json --out output/crc41258
& ./.venv/Scripts/python.exe -m crossmet_pmn report --results output/crc41258 --context examples/report_context/context.json --out reports/crc41258
```

## Linux

```sh
python3 -m venv .venv
./.venv/bin/python -m pip install -c docs/constraints.txt "./dist/crossmet_pmn-0.7.0-py3-none-any.whl[report]"
./.venv/bin/crossmet --version
./.venv/bin/crossmet validate --recipe examples/frozen_crc41258/recipe.json
./.venv/bin/crossmet run --recipe examples/frozen_crc41258/recipe.json --out output/crc41258
./.venv/bin/crossmet report --results output/crc41258 --context examples/report_context/context.json --out reports/crc41258
```

依赖安装可以联网，运行和浏览不需要联网。离线安装时，预先准备本平台的依赖wheel并在pip命令中添加`--no-index --find-links wheels`。将说明目录docs一并复制；constraints记录的是本次验收版本，不意味着所有允许版本均已测试。

## 查看与解释

打开`reports/crc41258/index.html`。默认D1；肺/肝两场景，75,012条排名、69份档案。 搜索覆盖完整候选池；若候选被当前筛选隐藏，可切换完整候选池。点击候选查看评分、证据和来源；方法切换不改变同一事实。

“胞外/分泌支持（E1/E2）”表示分析采用的候选范围。E1还具有已核查受体实验依据；E2的受体实验依据待确认，可以有数据库受体记录。两者不是可信度等级，不等于PMN作用已验证。Score不是概率或FDR；条件界不是置信区间。

评价页同时显示全部、可测和合资格阳性分母。报告只读结果，不重新计算评分；文献外链需要联网。分享报告时复制整个报告目录。重新生成报告需同时保留结果与示例的相对位置。

结果目录必须新建或为空；再次运行换一个输出目录。失败原因及处理见README中的故障指引。

搜索 MXRA5 可查看其 14 个受体单元中的 AGER 和 AXL。两者作为网络先验进入受体表达均值，所引牙髓研究没有检验结合。在 CRC 肺联合排序中，MXRA5 属于 E2，合资格名次为 53，未进入前 20。GDF15 则按有实验依据的 GFRAL/RET 系统计一个单元，ERBB2 在此配置中排除。具体字段见[受体选择与结合证据](result-identities.md#receiver-selection-and-binding-evidence)。
