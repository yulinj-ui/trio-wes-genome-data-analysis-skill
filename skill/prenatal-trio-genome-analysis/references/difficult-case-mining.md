# 疑难隐匿病例扩大挖掘手册（阶段⑤-B）

> 当标准严格筛选（罕见 + 高危害 + 遗传模式干净）结果为空，或候选基因高度解释表型但遗传模式不完全相符，或属复发/疑难病例时，启用本手册。核心是从“variant-first”切换到“**phenotype-first（表型优先反向搜索）**”。
>
> 配套扩展手册：
> - CNV/SV 补充扫描与 AlphaGenome 非编码/剪接评估：[cnv-sv-and-alphagenome.md](cnv-sv-and-alphagenome.md)
> - 下游 ACMG/CNV 并行评级接口：[pathogenicity-handoff.md](pathogenicity-handoff.md)

---

## 0. 总原则：表型优先反向搜索

1. 锁定表型对应的候选基因集合（定向 panel + HPO 关联基因 + 通路相邻基因；必要时用 `genomics` 插件中的 `opentargets-database` / `ensembl-database` 补充基因-表型关联）。
2. 对这些基因**放宽过滤**，把先证者在这些基因里携带的所有变异全部列出（频率放宽至 popmax ≤ 1–2%，含剪接区、内含子、UTR、同义变异）。
3. 已有辅助脚本可直接调用（位于 `~/Projects/trio-wes-genome-data-analysis-skill/pipeline/scripts/`）：
   - `pheno_reverse_search.py`：表型优先反向搜索 + 全基因组 ClinVar P/LP + HIGH impact 扫描
   - `carrier_scan_3C.py`：夫妇共同携带独立扫描（**不依赖先证者基因型**，排查双方携带同一变异或同基因不同变异）
4. 逐条人工审视下面第 1–6 类非经典情形，避免被严格过滤“误杀”。

---

## 1. 复合杂合 LP + VUS —— AR 第二等位救援

- **场景**：AR 疾病基因表型高度匹配，已找到一个 P/LP 等位，但第二个等位因仅是 VUS/剪接/同义/深内含子被严格过滤筛掉。
- **做法**：
  - 在该基因内主动寻找与已知致病等位处于**反式（trans，分别来自父母双方）**的第二个变异，放宽至 VUS、剪接区、同义影响剪接、UTR、深内含子（SpliceAI + AlphaGenome 双重评估）及单/多外显子 CNV。
  - **关键增益**：经 trio 确认反式后，该相位信息本身可作为 **PM3 证据**上调 VUS。调用 `gene-variant-pathogenicity` 时，必须在交接上下文中显式写明“与已知 P/LP 等位反式（已由 trio 验证）”。
  - **禁忌**：两个均未经独立验证的 VUS 不得互相赋 PM3（避免循环论证）。

## 2. 隐性病仅发现单个致病等位 —— 寻找“第二打击”

表型高度指向某 AR 基因但只找到单个 P/LP 等位，是“表型对但 WES 阴性”的头号原因，按性价比系统排查：
1. **覆盖盲区**：检查 `mosdepth` per-base / per-exon 深度，确认该基因是否存在捕获不足或 0 覆盖外显子。
2. **CNV / 单外显子缺失重复**：按 [cnv-sv-and-alphagenome.md](cnv-sv-and-alphagenome.md) 跑 mosdepth 外显子归一化深度比值扫描（WES）或 Delly SV/CNV（WGS/大片段），并结合 CMA 结果。
3. **深内含子 / 非经典剪接 / 调控区**：放宽内含子与 UTR 区间，结合 SpliceAI + **AlphaGenome** 评估剪接与表达调控效应；WES 未覆盖深内含子时建议 WGS 或 RNA-seq。
4. **UPD（单亲二体）**：若某变异在先证者为纯合、仅一方亲本杂合携带、另一方野生型，检查该染色体区域 ROH 与孟德尔错误分布。
5. **假基因干扰**：如 `PKD1`、部分 `CYP` / `SMN` / `STRC` 家族存在高度同源假基因，短读段易假阴，须在报告中注明并建议长读段/专项验证。

## 3. 外显不全 / 表现度可变

- 遗传自表型正常亲代的 AD 候选变异**不自动排除**；查询 ClinGen / 文献核实该基因-疾病对的外显率。
- 外显率明显 <100% 时，健康携带亲代不构成排除依据，**不应赋 BS2**（SVI 规范）；产前胎儿外显率本就不明，不可直接用产后外显率外推。
- 建议对携带亲代做针对性亚临床检查（如靶向超声/影像），并考虑修饰因素或二次打击模型（如 `TBX6` 亚效单倍型 + LoF）。

## 4. 女性 X 连锁 + 失活偏移（skewed XCI）

- 女性先证者携带 XLR 基因杂合致病变异时，若 X 失活偏向表达突变等位可发病，**不可仅凭杂合排除**。
- 同步排查 **X 连锁显性（XLD）** 与 **男性致死型 XL**（存活者多为女性胎儿）。
- 报告须明确：WES 无法判断 XCI 偏移，需补充 HUMARA 或 RNA 等位表达检测。

## 5. 亲代生殖腺嵌合（解释“复发但父母血样阴性”）

- 复发病例（尤其 Quad 两胎共有）中看似 `de novo` 的强候选，必须用 `samtools mpileup` 检查父母 CRAM 在该位点是否存在极低 VAF（1–10%）的 alt reads（标准 caller 会将其过滤）。
- 即使父母外周血 reads 为 0，仍不能排除生殖腺嵌合，遗传咨询中必须提示显著升高的再发风险与 PGT-M / 产前诊断价值。

## 6. 双重诊断 / 混合表型（blended phenotype）

- 当最佳候选只能解释部分核心表型（尤其是跨两个独立器官系统）时，**不要过早收手**（约 5% 分子确诊病例为双重诊断）。
- 将“尚未解释的表型子集”作为新的 phenotype-first 起点再跑一轮反向搜索与 CNV 检查。

## 7. 标准 WES 覆盖盲区与补充检测决策表

报告中必须显式列出下表对应的覆盖限度（WGS 场景则相应更新说明）：

| 变异类别 | 短读 WES 覆盖 | 短读 WGS 覆盖 | 补充检测建议 |
|---|---|---|---|
| CNV / 外显子级缺失重复 | 弱（可用 mosdepth 深度比值补扫） | 中-强（Delly CNV/SV） | CMA、MLPA、靶向 qPCR、WGS |
| 结构变异 / 平衡易位倒位 | 极弱 | 中（Delly SV） | 核型、光学图谱、长读段测序 |
| 深内含子 / 非经典剪接 | 弱（仅覆盖外显子侧翼） | 覆盖（SpliceAI + AlphaGenome） | WGS、RNA-seq |
| 动态重复扩增（FMR1/HTT 等） | 否 | 弱（需专用 caller） | 专项 PCR / Southern / 长读段 |
| 印记 / UPD | 否 | 可间接推断 ROH | MS-MLPA、SNP-array |
| 线粒体基因组 | 否（除非单独交付 mtDNA 文库） | 覆盖（但需防 NUMT） | 线粒体专项测序（`smt_call_mito.sh`） |
| 低比例嵌合（<10%） | 弱 | 弱 | 超深度测序、多组织取样 |
| 非编码调控区 | 否 | 覆盖（AlphaGenome 评估） | WGS + 功能实验 |

## 8. 实操命令速查（不重跑比对/call）

```bash
# 1. 按候选基因坐标从已注释 VCF 取全部变异（含内含子/UTR/同义）
bcftools view -r chrX:start-end "$RESULTDIR/${VCF_PREFIX}.annot.vcf.gz"

# 2. 复发 de novo 位点检查父母 CRAM 低 VAF 支持 reads
samtools mpileup -f "$REF_FASTA" -r chr1:pos-pos -q 10 -Q 20 "$WORKDIR/father.cram" "$WORKDIR/mother.cram"
```

## 收尾自检

- 患者的每一个核心表型是否都有候选解释？若否，是否已评估双重诊断或技术盲区？
- 候选基因已知疾病谱是否真正覆盖患者的具体表型？
- 若属复发病例，是否已评估生殖腺嵌合、Quad 两胎交集，并避免把“重复传递”误当致病证据？
- 阴性/不确定部分是否给出了明确的补充检测方向？
