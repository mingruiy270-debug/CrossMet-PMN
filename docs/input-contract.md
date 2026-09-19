# 本地标准输入与GEO设计检查

当前0.7.0保留三个6A.1冻结配方及6D.1处理后输入。一般入口支持人类CRC/PDAC与肺/肝背景；joint仅CRC。BRCA仅允许GSE42568已声明的source/Lung标本层探索合同，见[BRCA说明](brca.md)。inspect/prepare不从GSE自动拟合或下载矩阵；独立的fetch/fit-expression只适用于已支持固定CEL配方。

## 运行

Windows建议使用独立环境的python.exe -m crossmet_pmn，Linux可用crossmet；以下以crossmet表示同一入口。

```text
crossmet inspect --gse GSE253429 --out inspections/GSE253429
crossmet inspect --metadata metadata.soft --out inspections/local
crossmet prepare --config examples/raw_crc_rma/source/config.json --out inputs/crc
crossmet validate --recipe inputs/crc/recipe.json
crossmet run --recipe inputs/crc/recipe.json --out output/crc
crossmet report --results output/crc --out reports/crc
```

PDAC替换为examples/raw_pdac_rma/source/config.json；本发行示例提供完整统计起点，规范分量起点需按下述合同自行准备。示例来自已验收CRC/PDAC的原始统计列及固定背景，是软件接入复现，不是新队列或新增外部性能证据。所选派生材料按随附资源登记提供，不能将旧运行local_only字段当成当前全局许可结论。

## 配置和表职责

config.json声明study_id、cancer、species、profile、targets、input_kind、model、mapping、completeness、contrasts、design_review和各表相对路径。禁止路径逃出输入目录；输入/输出分开，已有结果不覆盖。

- universe.tsv：source_id、candidate_id（NCBIGene:整数）、gene、mapping_status（mapped/ambiguous/unmapped）。重复或歧义不取first；Excel日期化符号拒绝。
- statistics.tsv.gz：source_id、contrast_id、statistic、estimate、estimable、reason。每个原始基因及必需对比都要有记录，包括不可估计记录；不接收DEG筛选子集、绝对t、P值或旧Score。statistic_type限moderated_t或CR2_t，并非两者统计性质相同。支持尺度为log2、logCPM、author_VST、author_RMA_log2、log2_author_PLIER_plus1、log2_reference_ratio；raw_counts不作为已支持的t统计表达尺度。
- samples.tsv：sample_id、donor_id、analysis_unit_id、role、tissue、platform、treatment、batch、replicate_handling、include、exclusion_reason。未知治疗/批次写unknown，不推断为未治疗。技术重复必须有上游合并声明。
- contrasts：primary为原发肿瘤减正常原发组织；joint还需lesion_Lung和/或lesion_Liver。case_role/control_role、normal_tissue、pairing必须明确。支持的角色见真实示例，至少3名可确认供者/比较组。
- model：统计类型、尺度、来源、供者处理、设计列数/秩及残差自由度。检查声明的一致性；不会证明上游拟合真实或正确。design_review记录核对主体、依据与状态，无--yes绕过。
- background目录：背景rows.tsv.gz、完整参考成员及来源、固定标签表。CRC_C1与PDAC_PA1_main的S/K不按新U0重做CDF。背景内的目录不支持、映射歧义、无receiver与部分未知分别记录。
- components.tsv.gz：每基因×器官的Primary、适用Lesion、primary_effect、S/a/b/K及界限、资格和参考ID。必须与所选背景一致，并提供expression_references.json；不能只有分数或随意0—1数值。

准备会保留原始输入副本到source，生成规范分量、coverage.tsv和admission.json。统计起点的表达百分位在共同可估计且背景覆盖的整合宇宙中计算；资格过滤不改变该参考。coverage逐基因保留排除原因。完整性只能基于来源声明和结构核对，不认证用户声明真伪。

## 上下文与评价

formal_context为可选文件：candidate_id、target、contrast_id、estimate、SE、df、CI_lower、CI_upper、source_locator、correction_family，P_two/P_up/BH/BY可附。仅检查结构、范围和身份；不重拟合或重新校准。缺失时不补造P值或置信区间，不影响评分。

label_set默认null，新结果evaluation.tsv只有字段，不伪造零命中；可明确选择适用的BC1或PD1。只接受包内登记的冻结阳性身份/场景/研究家族，不开发新标签。已提供但无该器官严格阳性的状态，与未提供标签不同。MIF未测仍在总分母。

背景及模型共享不构成所有输入独立验证。新场景不自动获得旧候选人工事实或222条历史背景。Score不是概率或FDR；条件界不是置信区间；正式统计不进入资格Gate。

## GEO检查与停止

在线只访问GSE/GSM/GPL的metadata quick记录，平台的全库sample目录与表达表不读取；补充文件只列链接、不下载。没有解析出的供者或组织保持unknown，不按标题猜成事实。样本/平台缺失、SuperSeries、多平台都需人工设计核对。

inspected表示元数据解析，needs_design_resolution表示未解条件，validated_for_profile只表示输入合同通过。下载/读取/解析失败为failed；非支持任务为not_supported。inspect能正常写出诊断但仍未准入，因此不能仅按退出码把GSE转成可评分数据。

部分网络超时保留缺失GSM及原因；可以另存重试或提供本地SOFT/MINiML，不将部分结果伪装完整。任何inspect结果本身都不能直接交给run。

PDAC新入口的HBD、MMD2、TEC由冻结GPL6244原assignment唯一确定Entrez ID，对应稳定ID见固定背景与GPL6244探针映射；原6A.1的frozen_symbol身份保留不回写。对应数值与候选池未变化。

来源供者背景：CRC C1恶性22、成纤维11；PA1 main推定恶性14、成纤维9，均沿用既有至少50细胞/供者×谱系的支持规则。它们不是本次表达队列的样本量。样本tissue使用规范器官名Colon/Pancreas/Lung/Liver（大小写不敏感）；研究模型中其他受支持器官的样本可保留，即便本次只读取其中一个器官的对比。
