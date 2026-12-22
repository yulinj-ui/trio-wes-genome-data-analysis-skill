# 阶段⑤ → ⑥ 致病性评级交接与并行编排（DSH 版）

> 来源：上游 `yulinj-ui/trio-wes-genome-data-analysis-skill` 的
> `skill/prenatal-trio-genome-analysis/references/pathogenicity-handoff.md`（2026-12-22，
> `2.0.0-agy`）。本副本已将 Antigravity 的路径、工具名改为 DeepSeek Harness 的等价写法。

本手册规定如何把流水线 `05`（及阶段⑤-B 深挖）的候选变异，标准化交给 DSH 中已加载的
`gene-variant-pathogenicity`（当前本机副本 `0.8.2-local`）独立判读，并汇总为最终报告。
**先真正加载该技能的当前文本，再按它执行；不得凭记忆套用 ACMG 阈值。**

## 一、衔接原则

1. **声明候选来源 `source=internal_pipeline`**。这不是外院报告复核：本次流程有原始
   CRAM/VCF、家系基因型、深度、VAF 和 QC 实测值，应由这些实测值支持父母来源、反式相位
   和 de novo 判断。不要照搬“无原始数据”的默认模式；除非用户另外给了外院报告。

2. **dbNSFP 两阶段分工**：
   - `04_annotate.sh` 全量初筛用 ANNOVAR + `dbNSFP 4.7a`；
   - 阶段⑥精评用 `dbNSFP 5.4a`，以 `gene-variant-pathogenicity` 的 Step 0
     VariantValidator / GeneBe 双源校验与本地 T9 数据为准。
   - PP3/BP4 及转录本/HGVS 与初筛不同，应在报告注明“初筛 vs 精评”的差异，**不可两个版本混算证据**。

3. **AlphaGenome 不进入临床路径**。本技能为临床辅助，AlphaGenome 官方免费 API 条款限定
   非商业/理论研究，不能用于临床决策；本机也未安装该技能或包。不要借用
   `genomics` / `alphagenome-*` 名字或编造分数/链接，也不要将其分数写进
   ACMG/CNV 证据链、PP3/BP4 或患者版。数据库取数用
   `gene-variant-pathogenicity` 已内置途径。若用户另行明确批准纯研究分支，
   结果也只能在独立的非临床记录中，不得混入本报告。

4. **FAMILY_MODE=singleton 的证据上限**：无父母或配偶样本时，不得赋依赖父母验证的
   PS2/PM6，也不得写“已证实复合杂合反式”或凭相位赋 PM3；只能写“疑似、未定相”。
   亲缘门与 MCC 无对照，报告必须声明。`trio`/`quad` 还须带上真实通过的门控结果。

5. **脱敏**：候选上下文包只放 `CASE_ID`、HPO、变异和 QC，不含真实姓名、证件号、
   住址、原始无必要联系方式；报告正文同样脱敏。

6. **CNV 先过证据门**。正式 CNV 评分只接受 `cnv_evidence_gate.py` 输出的
   `cnv_confirmed_for_acmg.tsv` 中 `evidence_status=confirmed_by_orthogonal` 的条目。
   WES 无同批次正常对照的深度比值只能标 `screen_positive_unconfirmed`，最多出现在
   专业版的待验证候选栏，不可进入正式 CNV 五段式评分；`not_callable` 和
   `no_screen_signal_under_limitations` 都不能写成“已排除 CNV”。

## 二、每个候选的标准化交接上下文

```yaml
source: internal_pipeline
case_id: "<CASE_ID>"
family_mode: "trio | quad | singleton"
assay: "WES | WGS"
genome_build: "GRCh38"
proband_sex: "XX | XY | unknown"
phenotypes_hpo:
  - "HP:xxxxxxx (<英文名> / <中文>)"
kinship_and_mcc_status: "somalier/KING 结果、MCC 数值；singleton 写无对照"
variant:
  type: "SNV | Indel | CNV"
  genomic_coord: "chrX:pos ref>alt 或 chrX:start-end (DEL/DUP)"
  gene: "<GENE_SYMBOL>"
  initial_hgvs: "<来自 snpEff 的初筛 HGVS，待 Step 0 复核>"
  inheritance_model: "de_novo | AR_hom | AR_comphet | XL_hemi | XL_het_female | AD_inherited | quad_shared | singleton_het"
  genotypes_and_qc:
    proband: "0/1 (DP=xx, VAF=0.xx, GQ=xx)"
    mother: "0/0 (DP=xx, alt_reads=x)"
    father: "0/0 (DP=xx, alt_reads=x)"
    sib_if_quad: "0/1 (DP=xx, VAF=0.xx)"
  denovo_tier: "hiConfDeNovo | loConfDeNovo | NA"
  phase_and_special_context:
    trans_partner_variant: "<反式搭档的位点、已知致病性与相位依据；未定相写未定相>"
    incomplete_penetrance_note: "<遗传自无症状亲代时，核实过的外显不全证据>"
    skewed_xci_note: "<女性 XLR 杂合时；WES 不能测 XCI>"
    germline_mosaicism_note: "<复发家系，父母 CRAM mpileup 低 VAF 的实查结果>"
    cnv_evidence_status: "confirmed_by_orthogonal | screen_positive_unconfirmed | not_callable | no_screen_signal_under_limitations | refuted_by_orthogonal"
    cnv_confirmation_method: "<confirmed 时必填：CMA/CNV-seq/MLPA/qPCR 等>"
    cnv_confirmation_evidence: "<confirmed 时必填：脱敏报告号或证据文件引用>"
    alphagenome: "not_used_in_clinical_path"
```

若要做 de novo / 复合杂合判读，交给子代理前应已有原始 reads 的 AD/VAF 核查结果；
仅凭 caller 的 `0/0` 或 `1/2` 基因型不得写成“已排除亲代嵌合/已定相”。

## 三、并行评级（DSH 工具语义）

1. **1–8 个 Top 候选**：在同一条消息内并行启动最多 8 个 `subagent`，每个候选一个，
   每个子代理只判一个位点。给每个子代理完整上下文，并**明确要求它先调用 `skill` 加载
   `gene-variant-pathogenicity`**（子代理不自动继承主对话正文）。让它按该技能完成
   Step 0 和全部强制门控，返回证据链、分级和未决问题。
2. **超过 8 个**：先按表型匹配度与遗传模型压到 Top 8–10。确需批量时，只有用户明确
   要求多代理工作流或任务规模确实适合编排时才用 `workflow`；否则分批调用 `subagent`，
   不假定并发超过 8。不要为了并行而降低证据标准。
3. **主代理汇总时交叉复核**：
   - 是否存在两个 VUS 互相赋 PM3 的循环论证；
   - 是否把同一对父母的重复传递误计为 PS4/PP1 的独立证据；
   - 表型—基因关联是否具体、有实际核对过的来源；
   - singleton 是否误赋 PS2/PM6 或已定相 PM3；
   - 候选是否来自 WES/WGS 的初筛注释而非原始 reads 复核；
   - CNV 是否只有 `confirmed_by_orthogonal` 才进入正式评分；有无比深度阈值当确诊、
     把 `screen_positive_unconfirmed` 误送入 CNV 五段式、或把不可评估写成阴性。

## 四、最终报告与 PDF

1. 综合报告按主 `SKILL.md` 的输出规范、双交付物、五道门与三类变异清单执行。
   报告至少包含：病例与 HPO、数据质控、候选排序、Top 候选的 ACMG/CNV 证据链、
   疑难挖掘结果、**本次未覆盖清单**、不确定性及下一步验证。
   专业版可以单列“WES CNV 待验证候选（未确认，不具备诊断/分级效力）”；患者版在
   正交确认前不列。正式 CNV 评分只能引用 `cnv_confirmed_for_acmg.tsv`。
2. 结果写入 `$RESULTDIR/reports/`（不得写进 `refs/` 或 Git 仓库）。流水线脚本目录优先用
   `$TRIO_PIPELINE_DIR/scripts/report2pdf.py`，其次用本技能 `scripts/report2pdf.py`；
   `TRIO_PIPELINE_DIR` 未设时可回退到本机 `~/Projects/trio-wes-genome-data-analysis-skill/pipeline`。
3. PDF 命令的密码是占位符，不是固定口令：不要把真实密码写进报告、日志、聊天或提交记录。
   需要加密时按用户同意的安全渠道另传；若当前 DSH 文件沙箱不允许 PDF 工具写临时目录，
   按本技能“运行环境前提”请求放宽权限，不另造 HTML/LaTeX 转换流程。
4. 报告至少保留 AI 声明、技术覆盖盲区、实验室复核与遗传咨询免责声明。
