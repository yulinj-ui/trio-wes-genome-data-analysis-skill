# CNV / SV 补充扫描与 AlphaGenome 联动规范

> 本手册解决标准短读 SNV/Indel 流程的两大盲区：
> 1. **拷贝数变异（CNV）与结构变异（SV）**——依托本机 `genome-sv-v2`（`delly 2.6.0`）与 `trio`（`mosdepth`），并直接对接 `gene-variant-pathogenicity` 的 ClinGen 五段式 CNV 评分。
> 2. **深内含子、非经典剪接、UTR 与非编码调控变异**——依托本机已装 `genomics` 插件的 **AlphaGenome** 技能，补足 SpliceAI（尤其 T9 缺少 SpliceAI Indel 预计算库）与非编码区功能预测盲区。

---

## 一、CNV / SV 补充扫描方案（分 WES 与 WGS 场景）

### 1.1 触发时机
- **WGS 病例**：建议在阶段④完成后**常规执行** Delly SV + CNV 扫描。
- **WES 病例**：
  - 常规在阶段⑤-B（疑难深挖）启动，尤其是 **AR 隐性病仅找到单个 P/LP 变异（寻找外显子级第二打击）**、**标准筛选阴性**、或**表型高度提示微缺失/微重复综合征但未做 CMA** 时。
  - 若有既往 CMA 报告，优先交叉比对已知区间。

### 1.2 方案 A：WGS / 大片段 SV & CNV —— 本机 `genome-sv-v2`（`delly 2.6.0`）

本机已就绪独立环境 `~/miniforge3/envs/genome-sv-v2`（含 `delly 2.6.0`、`bcftools 1.24`），直接支持 CRAM 输入（通过 `-g "$REF_FASTA"` 解码，无需转回 BAM）。

#### (1) 家系联合 SV 检出（DEL / DUP / INV / BND）
```bash
export PATH="$HOME/miniforge3/envs/genome-sv-v2/bin:$PATH"
SVDIR="$RESULTDIR/sv"; mkdir -p "$SVDIR"

# 1) 家系联合 call（以 trio 为例；quad 传入 4 个 CRAM；singleton 传入 1 个 CRAM）
delly call -g "$REF_FASTA" \
  -o "$SVDIR/${VCF_PREFIX}.sv.bcf" \
  "$WORKDIR/${ID_FETUS}.cram" \
  "$WORKDIR/${ID_MOTHER}.cram" \
  "$WORKDIR/${ID_FATHER}.cram"

# 2) 转 VCF.gz 并建索引
bcftools view -Oz -o "$SVDIR/${VCF_PREFIX}.sv.vcf.gz" "$SVDIR/${VCF_PREFIX}.sv.bcf"
bcftools index -t "$SVDIR/${VCF_PREFIX}.sv.vcf.gz"

# 3) 过滤 PASS 且按家系遗传模式初筛（示例：提取与候选基因重叠的 PASS SV）
bcftools view -f PASS "$SVDIR/${VCF_PREFIX}.sv.vcf.gz" \
  | bedtools intersect -header -a stdin -b "$REFDIR/GRCh38/exons_cds.bed" \
  > "$SVDIR/${VCF_PREFIX}.sv.cds.vcf"
```
> **注意**：若仅对特定候选基因排查第二打击，可先只对目标区域外扩 ±50kb 检索 `bcftools view -r chr:start-end`，快速复核断裂点与父母基因型（`GT` / `DR` / `DV` / `RR` / `RV`）。

#### (2) WGS 读深 CNV 检出（`delly cnv`，需 WGS 均匀覆盖）
- 仅推荐用于 **WGS**（WES 捕获偏好会导致 read-depth 假阳性高）。
- 若缺少 Delly mappability 文件（`Homo_sapiens.GRCh38.dna.primary_assembly.fa.r101.s501.blacklistmerged.gz`），先下载至 `/Volumes/T9/genomics/refs/GRCh38/` 后运行：
  ```bash
  delly cnv -g "$REF_FASTA" -m "$REFDIR/GRCh38/delly_mappability.hg38.gz" \
    -c "$SVDIR/${ID_FETUS}.cnv.cov.gz" \
    -o "$SVDIR/${ID_FETUS}.cnv.bcf" \
    "$WORKDIR/${ID_FETUS}.cram"
  ```

### 1.3 方案 B：WES 目标基因外显子级 CNV —— `mosdepth` 归一化深度比值扫描

WES 对单/多外显子缺失重复，**同一批次家系内部（Trio/Quad）外显子归一化深度比值**比通用 SV caller 灵敏度更高，且无需新装工具（复用 `trio` 环境 `mosdepth`）：

1. **提取目标基因（或全 CDS）外显子均值深度**：
   ```bash
   # 在 trio 环境下，以 exons_cds.bed 或靶向基因 BED 跑 mosdepth
   mosdepth -t 4 -f "$REF_FASTA" --by "$TARGET_BED" --no-per-base \
     "$RESULTDIR/cnv/${SAMPLE_ID}" "$WORKDIR/${SAMPLE_ID}.cram"
   ```
2. **样本自身深度归一化 + 亲子比值判定**：
   - 每个样本先计算每个外显子深度除以其自身常染色体中位深度（`norm_depth = exon_depth / sample_median_depth`），消除测序总量差异。
   - 计算 `ratio = proband_norm / mean(father_norm, mother_norm)`（若检查遗传自一方的缺失，分别比对父与母）：
     - `ratio < 0.65`（且父母深度均 ≥30x）：高度疑似**杂合缺失（DEL）**；若父母一方约 0.5、另一方约 1.0，则可同步确定亲本来源（助力 AR 复合杂合反式确认）。
     - `ratio < 0.15`：疑似**纯合缺失**（或男性 X 连锁半合缺失）。
     - `ratio > 1.35`：疑似**重复（DUP）**。
   - 对疑似外显子缺失/重复，务必用 `samtools depth` 抽查侧翼与断点 reads，确认非低捕获区或假基因比对伪影。

### 1.4 CNV 检出后直接对接 `gene-variant-pathogenicity` 五段式评级

确认候选 CNV 区间（`GRCh38 chr:start-end`，类型 `DEL` / `DUP`，遗传来源 `de novo / maternal / paternal / unknown`）后，直接纳入阶段⑥，调用 `gene-variant-pathogenicity` 走 **ClinGen/ACMG 2020 五段式 CNV 评分**（自动核对 T9 上的 `clingen_dosage.tsv` 单倍不足/三倍敏感基因、覆盖蛋白编码基因数与重叠区域），并在报告中注明“由 WES/WGS 推断，临床确诊需 CMA/MLPA/qPCR 验证”。

---

## 二、AlphaGenome 联动规范（非编码 / 剪接 / 表达调控深挖）

本机 `genomics` 插件已内置三项 AlphaGenome 技能，可在阶段⑤-B 与阶段⑥按需直接调用：
- `alphagenome-variant-impact-score`：批量或单点查询预计算 **AlphaGenome Variant Impact（AVI）** 分数（支持 1-based VCF 坐标 `chr:pos:ref:alt` 与局部饱和诱变扫描）。
- `alphagenome-model`：运行实时 DNA 序列预测、变异/区间打分、组织特异性表达/剪接/染色质轨道对比（GRCh38）。
- `alphagenome-atlas-website-links`：生成可点击的 AlphaGenome Atlas 深链接，附于最终报告供临床遗传学家可视化核查 ref vs alt 轨道差异。

### 2.1 何时触发 AlphaGenome 联动
满足以下任一场景即触发：
1. **SpliceAI 缺失或处于灰区**：
   - **Indel 剪接变异**（T9 当前仅有 `spliceai_scores.masked.snv.hg38.vcf.gz`，缺少 Indel 预计算库，凡靠近外显子边界 ±50bp 的 Indel 必用 AlphaGenome 补评）。
   - **同义变异 / 剪接区灰区变异**（SpliceAI Δ 处于 `0.1–0.5` 区间，需结合 AlphaGenome 剪接站点与 RNA 轨道交叉佐证）。
2. **AR 隐性病第二打击 / 深内含子 / 5'UTR / 3'UTR / 启动子变异**：
   - WGS 或 WES 侧翼发现的候选非编码变异，用 AlphaGenome 评估其对目标基因在相关发育/受累组织中的 **RNA 表达、剪接（SPLICE_SITES / SPLICE_JUNCTIONS）、CAGE/ATAC/DNase 染色质开放性** 的定向改变。
3. **非编码区或调控元件候选（WGS 重点）**：
   - 配合 `encode-ccres-database`（cCRE 调控元件）与 `ucsc-conservation-and-tfbs`（保守性与 TFBS）形成多维度非编码功能证据。

### 2.2 与 ACMG 证据体系的合规边界（重要）
- AlphaGenome 预测结果属于 **计算预测证据（PP3/BP4 辅助或非编码功能先验）**，**不得直接替代实验功能证据（PS3）或 SpliceAI 的 VCEP 既有标定阈值**。
- 在传入 `gene-variant-pathogenicity` 和写入最终报告时，必须：
  1. 明确列出 AlphaGenome 模态（如 `RNA_SEQ`、`SPLICE_SITES`、`SPLICE_JUNCTIONS`）、相关组织与 ref vs alt 方向性；
  2. 附带 AlphaGenome Atlas 可视化深链接（由 `alphagenome-atlas-website-links` 生成）；
  3. 若 AlphaGenome 强烈提示剪接异常或表达下调，在下一步建议中明确提出 **RNA-seq / minigene 功能验证**，以此争取后续上调至 PS3。
