# 阶段⑤ → ⑥ 致病性评级交接与并行编排规范

> 本手册规定如何把流水线 `05`（及阶段⑤-B 深挖）产出的候选变异，标准化交付给本机已安装的 [`gene-variant-pathogenicity`](~/.gemini/config/plugins/gene-variant-pathogenicity/skills/gene-variant-pathogenicity/SKILL.md)（`v0.8.2-local`）进行独立 ACMG/CNV 致病性评级，并汇总为最终中文报告。

---

## 一、核心衔接原则（消除模式冲突与版本差）

1. **显式声明来源为“本机下机数据自产候选”（`source = internal_pipeline`）**：
   - `gene-variant-pathogenicity` 默认面向“外院报告一次性独立辅助复核”（无原始 BAM/CRAM）。
   - 由本流程调用时，必须显式告知子代理：**这是本机家系测序流水线自产候选，拥有完整 CRAM/VCF、家系基因型、读取深度与 VAF**，因此：
     - 报告无需输出“与外院报告评级差异”对照栏（除非用户额外提供了外院报告用于比对）；
     - 父母来源、反式相位（PM3）、de novo 后验（`hiConfDeNovo` + 父母深度/VAF + 亲缘确认 → PS2/PM6）、样本性别与 MCC 均以本机实测为准；
     - 若 `FAMILY_MODE=singleton`，必须显式注明“无父母样本验证”，禁止赋 `PS2/PM6`，复合杂合相位仅标“未定相”。
2. **dbNSFP 版本分工与显式标注**：
   - 流水线 `04_annotate.sh` 批量初筛使用 T9 上的 ANNOVAR + **`dbNSFP 4.7a`**；
   - `gene-variant-pathogenicity` 精评使用 T9 本地 tabix 索引的 **`dbNSFP 5.4a`**（`/Volumes/T9/genomics/refs/annot/dbNSFP/5.4a/dbNSFP5.4a_grch38.gz`）。
   - **规则**：最终 ACMG 证据判定（PP3/BP4 积分）**一律以精评阶段 `dbNSFP 5.4a` + Step 0 VariantValidator/GeneBe 双源验证结果为准**；若与初筛 `4.7a` 或 snpEff 转录本命名存在差异，在报告中一行注明原因。
3. **缺失外部技能的本机替代**：
   - 原仓库 `06_interpret_with_claude.md` 提及的 `franklin-variant-lookup` 与 `prenatal-report-interpreter` 本机未安装；
   - 外部数据库对标改由 `gene-variant-pathogenicity` 内置三源取数（VariantValidator / GeneBe / ClinVar / gnomAD / ClinGen CSpec）补齐；若本机另有 `clinvar-database` / `gnomad-database` / `ensembl-database` 等插件才使用，没有则明确写未执行，不用 AlphaGenome 替代临床证据；
   - 报告格式统一采用 `gene-variant-pathogenicity` 的产前/临床十模块风格并外加本流程的病例摘要、质控小结与盲区声明。
4. **临床辅助的 CNV 证据门控（2026-12-22 更新）**：
   - 无同批次正常对照的 WES 深度信号、Delly 发现都只能是 `screen_positive_unconfirmed`；
     只有 `cnv_evidence_gate.py` 的 `cnv_confirmed_for_acmg.tsv` 中
     `evidence_status=confirmed_by_orthogonal`（有 confirmation_method/
     confirmation_evidence）才可进入正式 CNV 五段式评分。
   - 未确认 CNV 只能在专业版列为待验证候选，不能赋 ACMG/CNV 分级或写进患者版；
     `not_callable`/`no_screen_signal_under_limitations` 不得写成“排除 CNV”。
5. **AlphaGenome 不进入临床路径**：官方免费 API 限非商业/理论研究且不作临床决策，
   不将其分数写入 PP3/BP4、ACMG/CNV 证据链或患者版。剪接/非编码证据优先
   RNA-seq/minigene；SpliceAI Indel 库缺失须明确列为未充分评估。

---

## 二、标准候选交接上下文包（喂给每个评级子代理）

对每个进入阶段⑥的 Top 候选（SNV/Indel 或 CNV），主代理在调用 `invoke_subagent` 前，必须整理并传入如下结构化信息（**严禁传入患者真实姓名、身份证号等 PII，只传脱敏 `CASE_ID`、表型 HPO 与变异信息**）：

```yaml
source: internal_pipeline
case_id: "<CASE_ID>"
family_mode: "trio | quad | singleton"
assay: "WES | WGS"
genome_build: "GRCh38"
proband_sex: "XX | XY | unknown"
phenotypes_hpo:
  - "HP:xxxxxxx (<英文名> / <中文>)"
kinship_and_mcc_status: "somalier/KING 亲缘确认正常，MCC < 0.05（或 singleton 无对照）"

variant:
  type: "SNV | Indel | CNV"
  # SNV/Indel 填坐标 + 初筛 HGVS；CNV 填区间 + DEL/DUP
  genomic_coord: "chrX:pos ref>alt  # 或 chrX:start-end (DEL/DUP)"
  gene: "<GENE_SYMBOL>"
  initial_hgvs: "<NM_xxxx.x:c.xxx (来自 snpEff，待 Step 0 复核)>"
  inheritance_model: "de_novo | AR_hom | AR_comphet | XL_hemi | XL_het_female | AD_inherited | quad_shared | singleton_het"
  genotypes_and_qc:
    proband: "0/1 (DP=xx, VAF=0.xx, GQ=xx)"
    mother: "0/0 (DP=xx, alt_reads=x)"
    father: "0/0 (DP=xx, alt_reads=x)"
    sib_if_quad: "0/1 (DP=xx, VAF=0.xx)"
  denovo_tier: "hiConfDeNovo | loConfDeNovo | NA"
  phase_and_special_context:
    # 关键！以下信息直接决定 PM3 / PS2 / BS2 判定
    trans_partner_variant: "<若为 AR 复合杂合，写明反式搭档变异及其已知致病性>"
    incomplete_penetrance_note: "<若遗传自健康亲代，是否已知外显不全>"
    skewed_xci_note: "<若女性 XLR 杂合>"
    germline_mosaicism_note: "<若复发病例父母 CRAM mpileup 检出极低 VAF>"
    cnv_evidence_status: "confirmed_by_orthogonal | screen_positive_unconfirmed | not_callable | no_screen_signal_under_limitations | refuted_by_orthogonal"
    cnv_confirmation_method: "<confirmed 时必填：CMA/CNV-seq/MLPA/qPCR 等>"
    cnv_confirmation_evidence: "<confirmed 时必填：脱敏报告号或证据引用>"
    alphagenome: "not_used_in_clinical_path"
```

---

## 三、并行评级调度策略

1. **1–8 个 Top 候选**：
   - 使用 **`invoke_subagent`**（`TypeName: "self"`，每个候选独立 `Role`，如 `"ACMG Grader - GREB1L"`）**在同一回合并行派发**。
   - 每个子代理独立读取并严格执行 `gene-variant-pathogenicity` 技能（包含 Step 0 蛋白强制验证、频率九态门控、本地 dbNSFP 5.4a、VCEP 优先规则、PVS1/PM3/CNV 五段式评分），返回精简结构化评级摘要 + 完整证据链 Markdown。
   - 主代理收到全部子代理回报后，**不做轮询**，直接进入交叉复核与综合排序。
2. **超过 8 个候选（如大批量回顾或宽筛选）**：
   - 先按表型匹配度与遗传模型压缩至 Top 8–10；若确需批量评级，使用 **`run_workflow`** 编写 Python 并发工作流扇出调用并聚合结果。
3. **主代理交叉复核铁律**：
   - 核对是否存在 **PM3 循环论证**（两个 VUS 互证）；
   - 核对是否把 **同一对父母的重复传递** 误计入 PP1/PS4；
   - 核对 **表型-基因疾病谱匹配度** 是否诚实客观；
   - 核对 **singleton 模式** 是否误赋了需要父母验证的 `PS2/PM6` 或已定相 `PM3`。
   - 核对 **CNV 是否只有 `confirmed_by_orthogonal` 才进入正式 CNV 评分**；
     无同批 PoN 的 WES 提示不得被当作确诊或写成阴性。

---

## 四、最终综合报告与 PDF 交付

1. 将汇总报告保存至病例结果目录：`$RESULTDIR/reports/${CASE_ID}_comprehensive_report.md`（不写入仓库、不混入 T9 `refs/`）。
2. 如需外发审阅或加密归档，调用流水线自带零依赖脚本生成 PDF：
   ```bash
   python3 ~/Projects/trio-wes-genome-data-analysis-skill/pipeline/scripts/report2pdf.py \
     "$RESULTDIR/reports/${CASE_ID}_comprehensive_report.md" \
     -o "$RESULTDIR/reports/${CASE_ID}_comprehensive_report.pdf" \
     --password <8位密码>
   ```
3. 报告末尾必须保留**免责声明**与**本流程技术覆盖盲区表**。
4. 报告应单列 CNV 证据状态：正式 CNV 评分只引用 `cnv_confirmed_for_acmg.tsv`；
   专业版可将 `cnv_professional_pending.tsv` 列为未确认待验证候选，患者版确认前不列。
