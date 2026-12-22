---
name: prenatal-trio-genome-analysis
description: 编排单人及家系 WES/WGS，从 FASTQ、BAM/CRAM 或 VCF 到 SNV/Indel、CNV/SV、ROH 候选和中文报告；调用独立评级技能完成证据审核。适用于病例分析与流程维护，检测能力受资源和验证状态限制。
metadata:
  version: 2.0.1-dev
---

# 单人及家系基因组分析

使用本包的确定性程序处理全量数据；逐变异医学证据由 `gene-variant-pathogenicity` 处理。先读 [运行与输入契约](references/workflow.md)；部署、数据库修复或验收读 [验证状态与限制](references/validation.md)。

## 入口

`python3 scripts/genomeflow.py plan --case case.json --out plan.json`

审阅计划中的模块、输入身份与资源状态后，执行：

`python3 scripts/genomeflow.py run --case case.json`

单人、duo、trio、quad、一般 PED 使用同一份样本记录模型。缺失亲本用 null；不根据样本列位置或文件名推定身份。产前 HPO 必须区分已观察、明确不存在、孕周/方法无法判断，并保留原文与本次妊娠对应关系。已明确确认的信息沿用，无需反复确认。

## 执行要求

- 原始测序文件只读；使用独立 case_id/output，禁止 source 历史 config.sh。每步独立暂存目录；成功才发布，失败阻断依赖。配置、代码或输入变更用新运行目录。
- 预检/工具启动/合成测试不代表真实数据检测性能已验证。按模块记录 planned、completed、failed、unavailable、not_run。未运行不能写未检出。
- 频率状态 observed、absent_from_dataset、unavailable、query_failed 分开；`-1` 和 `.` 不转换为 AF=0。坏库由清单禁用，禁止使用部分查询结果判断缺失。
- 基因型按 ALT 和 sample_id 解析，保留所有匹配等位的转录本注释。MNV、低 VAF、高同源区、倍性异常和边界不确定性保留复核标志，不能凭经验阈值裁决真假。
- 新发与反式是候选事实，不自动赋 PS2/PM3。亲缘未核实、亲本位点质量不足、嵌合未解决时保持未知。单人数据限制本次家系推断，不禁止使用独立外部证据。
- WES-CNV 要求匹配参考模型及依赖；WGS-CNV/SV 使用锁定版本；ROH 从完整常见标记计算。WES ROH 需专门验证；ROH 不等于 UPD，异源单亲二体和印记异常需专项解释。

资源清单含 `dbnsfp54` 时默认接入批量注释；`annotation.dbnsfp=false` 可显式关闭。完整 `run` 核验数据及索引 SHA256，失败阻断候选。全部匹配行保留在 `steps/snv.dbnsfp/dbnsfp.sqlite`，候选与评级交接携带原始转录本相关值。频率选择及输出字段见运行与输入契约。

## 候选与评级

保留表型优先反向搜索、外显不全、SNV+CNV 第二打击、复发/亲代嵌合、女性 X 连锁、覆盖盲区与双重诊断路径。`phenotype_genes` 中的基因不受 HIGH/MODERATE 后果筛选限制；数据库缺失时不能宣称扩大挖掘完整。

对 `rating_handoff.json` 中候选读取已安装 `gene-variant-pathogenicity/SKILL.md`，按基因—疾病—遗传方式检查适用 VCEP，再准备有真实来源的 assisted_case 输入。不得把技术交接 JSON 直接当已审核账本，也不得自动填入 approved=true 或 ACMG 代码。`rate` 命令仅执行已经完成证据审核的输入。

CNV 单独走 ACMG/ClinGen 五段框架；当前评级技能部分自动化 Section2，其余条目仍需逐项证据审核。ROH 本身不套序列变异五级分类。mtDNA、STR、复杂重排/UPD 不在本版完整检测范围内。

## 交付

程序生成候选 TSV/JSON、CNV/SV 与 ROH 整合 JSON、技术 HTML、模块状态、命令日志与哈希。技术 HTML 明示尚未评级，不代替临床正文。完成逐变异审核后按评级技能生成中文专业正文和技术附录；产前另准备患者版。需要 PDF 时使用 PDF 技能渲染检查，不能把未生成的文件说成已交付。

分别说明变异致病性、当前表型解释、验证状态、局限。附带发现和父母携带者扫描按事先约定范围；未评估明确标注。报告保留“本报告包含 AI 生成的内容，所有结论须经有资质临床遗传学家/遗传咨询师复核后方可用于临床决策”，不冒充临床签发人。
