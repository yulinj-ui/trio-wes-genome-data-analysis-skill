# CNV / SV 补充扫描、证据门控与 AlphaGenome 边界（Antigravity / 通用临床辅助版）

> 上游同步：`yulinj-ui/trio-wes-genome-data-analysis-skill`，2026-12-22，`2.0.0-agy`。
> 2026-12-22 后续共识：本技能用于**临床辅助**；典型家系 WES 难有同捕获批次正常对照。
> 因此 WES CNV 只做有限筛查，未确认信号不能进入正式 ACMG/CNV 判读。

标准短读 SNV/Indel 流程有两个盲区：CNV/SV，以及深内含子/调控区/非经典剪接。
**本手册的所有 CNV 输出都是待验证候选或不可评估记录，不是自动确诊。**
同样，AlphaGenome 在临床路径中不接入 —— 见第六节。

## 一、能力与资产预检

- 在 `genome-sv-v2` 环境确认 `delly` 可执行；在 `trio` 环境确认 `mosdepth`、`bcftools`、
  `samtools` 可执行。2026-12-22 巡检为 `delly 2.6.0`、`mosdepth 0.3.14`、
  `bcftools 1.24`、`samtools 1.23.1`；运行前应重新确认。
- 参考/CRAM/结果路径用 `config.sh` 的 `REF_FASTA`、`WORKDIR`、`RESULTDIR`。
  当前未发现可直接复用的同捕获批次 WES 正常对照（PoN）；T9 常规目录也未找到
  可选的 Delly 排除区/blacklist。Delly 2.6 的 `cnv` 默认使用内置 uniqueness/GC 校正
  并有 `-x` 排除区选项；没有排除文件时要记录为限制，不能声称已做 mask。
- 仅有实际 `CAPTURE_BED` 才能做可靠的 WES 目标区深度分析；通用 CDS BED 只能粗略筛查。

## 二、CNV 证据状态合同（强制）

输入表为 `$RESULTDIR/cnv/cnv_candidates.tsv`。必需列：

```text
cnv_id  case_id  family_mode  assay  genome_build  chrom  start  end
cnv_type  genes  evidence_status  confirmation_method  confirmation_evidence  source_tool
```

其余测量列（例如 `depth_ratio`、`zscore`、`exon_count`）可以保留，门控会原样传递。
`cnv_type` 目前只接受 `DEL`/`DUP`；`genome_build` 必须为 `GRCh38`；同一张表只能有一个
`case_id` 和一个 `family_mode`。

| `evidence_status` | 临床含义 | 门控后用途 |
|---|---|---|
| `confirmed_by_orthogonal` | 由 CMA/CNV-seq/MLPA/qPCR 等正交方法确认，必须写 `confirmation_method` 与可追溯的 `confirmation_evidence` | 唯一可进入正式 CNV 五段式评分的状态 |
| `screen_positive_unconfirmed` | WES/WGS 筛查有信号，尚无正交确认 | 仅专业版列为「待验证候选」；不得赋 ACMG/CNV 分级 |
| `not_callable` | 覆盖或可比对性不足，不能评估 | 写「不可评估」，不是阴性 |
| `no_screen_signal_under_limitations` | 在明确限制条件下没筛到信号 | 写「未筛到，不排除」，不是无 CNV |
| `refuted_by_orthogonal` | 筛查提示过，正交方法未确认/否定 | 留否定记录，不进入正式评分 |

**只有 `confirmed_by_orthogonal` 可以送 `gene-variant-pathogenicity` 做正式 CNV 评分。**
`screen_positive_unconfirmed` 可以按医生要求出现在**专业版**内部候选栏，写明“未确认、
需正交验证、不得据此外推诊断或干预”；患者版在确认前不得把它写成诊断。
来源为 WES 的深度比、`delly` 信号本身都不满足 `confirmed_by_orthogonal`。

### 可执行门控

```bash
mkdir -p "$RESULTDIR/cnv"
python3 "$TRIO_PIPELINE_DIR/scripts/cnv_evidence_gate.py" \
  --input "$RESULTDIR/cnv/cnv_candidates.tsv" \
  --outdir "$RESULTDIR/cnv"
```

输出：

- `cnv_gate_results.tsv`：所有行加上 `gate_decision` / `gate_reason`；
- `cnv_confirmed_for_acmg.tsv`：仅正交确认、可进入正式 CNV 评分的行；
- `cnv_professional_pending.tsv`：仅专业版待验证候选；
- `cnv_excluded_by_validation.tsv`：正交否定的记录；
- `cnv_gate_summary.json`：计数、状态定义和策略，不含病例明细。

门控缺必需列、未知状态、跨病例混表、`confirmation_method`/`evidence` 为空、非 GRCh38
或非 DEL/DUP 时以非零退出；**不能用手工绕过修表后继续走正式评分**。

## 三、WES：无同批次对照时只做有限筛查

WES 对单/多外显子缺失重复敏感度有限。对某一个待分析家系，同捕获批次正常对照常常拿不到；
因此不能宣称全外显子 CNV 已独立检出，也不能定义通用阈值。

推荐只做两种用途：

1. **候选基因的第二打击提示**（优先）：AR 基因已有一个 P/LP 等位时，查看该基因
   各外显子的相对覆盖深度、连续性和外显子长度/GC 偏差。多个连续外显子明显低覆盖才值得
   提示做该基因 MLPA/qPCR/CNV-seq；单个外显子轻度偏离不能当可靠候选。
2. **表型高度提示微缺失/重复时用于决定是否补 CMA**。只输出“建议正交验证”，不能确诊。

### WES 执行：按候选基因取外显子后再提示

`wes_exon_coverage_hint.py` 已实现受限流程：先从 ANNOVAR `hg38_refGeneWithVer.txt`
按基因选 **CDS 最长转录本**，把外显子写成 BED；然后用 `mosdepth` 取每样本的外显子
均值深度；最后按样本内常染色体中位深度归一化，只对**连续 ≥2 个同向外显子**给出
`screen_positive_unconfirmed`。它是提示，不是 CNV 检出验证。

```bash
HINT="$RESULTDIR/cnv/wes_hint"; mkdir -p "$HINT/coverage"
python3 "$TRIO_PIPELINE_DIR/scripts/wes_exon_coverage_hint.py" prepare \
  --refgene "$REFDIR/../tools/annovar/humandb/hg38_refGeneWithVer.txt" \
  --genes-file /path/to/candidate_genes.txt \
  --out-bed "$HINT/wes_exon_targets.bed" --metadata-out "$HINT/wes_exon_targets.meta.tsv"

for sid in $(all_sample_ids); do
  mosdepth -t "$THREADS" -f "$REF_FASTA" --no-per-base --by "$HINT/wes_exon_targets.bed" \
    "$HINT/coverage/$sid" "$WORKDIR/$sid/$sid.final.cram"
done

ROLE_ARGS=(--proband "$ID_FETUS")
case "$FAMILY_MODE" in
  trio) ROLE_ARGS+=(--mother "$ID_MOTHER" --father "$ID_FATHER") ;;
  quad) ROLE_ARGS+=(--mother "$ID_MOTHER" --father "$ID_FATHER" --sibling "$ID_FETUS1") ;;
esac
python3 "$TRIO_PIPELINE_DIR/scripts/wes_exon_coverage_hint.py" scan \
  --case-id "$CASE_ID" --family-mode "$FAMILY_MODE" \
  --coverage-dir "$HINT/coverage" "${ROLE_ARGS[@]}" \
  --exon-metadata "$HINT/wes_exon_targets.meta.tsv" --outdir "$HINT"
```

按模式只传实际存在的角色：Trio 传父母，Quad 再传 `--sibling "$ID_FETUS1"`，
Singleton 只传 `--proband`。`scan` 会拒绝缺角色、重复 ID 或 Singleton 带父母样本。

`wes_cnv_candidates.tsv` 可交给 `cnv_evidence_gate.py`；`wes_gene_summary.tsv` 另记
`no_screen_signal_under_limitations`/`not_callable`，`wes_exon_metrics.tsv` 保留每外显子
深度与比值，`wes_hint_summary.json` 记录参数、计数与限制。默认 `screen-low=0.65`、
`screen-high=1.35` 只是可覆盖的**未校准筛查参数**（`--screen-low/--screen-high`），
不是临床 cutoff；`--min-exon-mean-depth=20`、`--min-exons=2` 同样只是保守的筛查设置。
只评估常染色体；X/Y 需要另行性别感知分析。

**父母深度不等于正常对照。** Trio/Quad 的 `family_observation` 仅说同向信号是否见于其他
样本，不是遗传或致病性确认。遗传性 CNV 可能父母也有；不能只比“胎儿 ÷ 父母均值”。
没有 PoN 时报告必须写：
“WES 外显子深度筛查在无同批次对照下进行，未确认信号需 CMA/MLPA/qPCR/CNV-seq 验证；
本方法不能排除 CNV。” 不得写“WES-CNV 阴性/已排除 CNV”。

已有 CMA 阳性病例只作阳性对照：可用来评估不同捕获 kit/批次下大致能否筛到，
但不能用来声称同批次阈值已校准或假阳性率已估出。若要做性能评估，最好同时找同 kit 的
CMA 阴性/覆盖不足历史病例；否则只能写“筛查性能未建立”。

## 四、WGS / 大片段 SV —— Delly 2.6 封装与候选转换

WGS 或明确大片段 SV 指征时，用 `wgs_delly_wrapper.sh`。**Delly 2.6.0 的 SV 子命令
是 `sr`，旧版 `delly call` 在本机 2.6.0 会报 `Unrecognized command call`。** 封装已按
实际 2.6 命令生成：

```bash
bash "$TRIO_PIPELINE_DIR/scripts/wgs_delly_wrapper.sh" all   # 或 sr / cnv
```

- 按配置自动取 `all_sample_ids` 的 `$WORKDIR/<ID>/<ID>.final.cram`，Trio 3 个、Quad 4 个、
  Singleton 1 个；先校验 `ASSAY=WGS`、CRAM 和 `.crai`，不匹配就停。
- `sr`：`delly sr -g "$REF_FASTA" -h "$THREADS" -o ... <all CRAMs>` → `delly filter
  -f germline -p` → `bcftools view -Oz`/`index`。`cnv`：**每样本** `delly cnv -m germline`
  → 同样的 germline PASS 过滤。`delly cnv` 只用于 WGS，不能移植到 WES。
- 可用 `DELLY_EXCLUDE_BED` 传排除区 BED（`-x`，可选）。缺排除文件时记录限制，
  不等于已做完整 mappability mask；Delly 2.6 的 uniqueness/GC 行为以版本默认值为准。
- 封装随后调用 `delly_to_cnv_candidates.py`：
  `wgs_delly_sv_candidates.tsv` 保留 DEL/DUP/INS/INV/BND（供审阅），
  `wgs_delly_cnv_candidates.tsv` 只抽取**常染色体 DEL/DUP**且 `FILTER=PASS`、有 alt
  carrier 的行；所有行的 `evidence_status` **恒为 `screen_positive_unconfirmed`**；
  `qual/filter/carriers/genotypes/genes` 来自 `bcftools query` 的 SVTYPE/END/GT 与
  refGene 重叠。X/Y 的 CNV 默认不进入此表，需性别感知单独分析。
- 包装器还会自动运行 `cnv_evidence_gate.py`，输出在 `$RESULTDIR/sv/delly/gate/`；
  未确认行只进专业版待验证，不会因为 Delly 调用就进正式 CNV 五段式评分。
- Delly 不需要同批次正常对照，但仍会假阳性和受覆盖偏差影响；临床报告中的 CNV
  仍要通过 CMA/MLPA/qPCR/CNV-seq 或可靠正交证据确认。

## 五、正交确认与正式 CNV 评分

只有 gate 的 `cnv_confirmed_for_acmg.tsv` 可以进入 `gene-variant-pathogenicity` 的
ClinGen/ACMG CNV 五段式评分。交接前写清坐标（GRCh38）、DEL/DUP、大小、包含基因、
遗传来源、确认方法与证据编号。报告中必须区分：

- 正交方法确认的 CNV（可正式评分）；
- WES/WGS 深度/断点提示、待验证（专业版列明，非分级、非患者版诊断）；
- 不可评估/未筛到（不能写成排除）。

## 六、AlphaGenome：临床路径不接入

本技能用于临床辅助，**AlphaGenome 默认禁用，不能进入送检报告、ACMG 证据链或患者版**。

我于 2026-12-22 查阅的官方 [AlphaGenome API README](https://github.com/google-deepmind/alphagenome)
说明：免费 API 仅限非商业用途；预测用于理论研究，**不得用于临床决策**。商业使用有独立
Google Cloud 渠道与条款。这个许可边界不是装一个 Python 包或 Agent 技能能解决的。

因此：

- 不要因为 Antigravity 上游文档提到 `genomics` 插件、AlphaGenome Atlas 链接就假定本机可用。
- 临床辅助路径不运行 AlphaGenome；SpliceAI/ClinGen 等已有预测只按 `gene-variant-pathogenicity`
  当前的适用规则使用。AlphaGenome **不直接赋 PP3/BP4、不替代 PS3，也不替代 RNA 功能验证**。
- 如果未来做纯研究探索：必须使用独立目录、独立结果、不得混入临床报告；先获得用户同意和
  适用的商业/许可条款，记录模型版本、日期、组织 ontology、输入坐标和原始输出；只发送最少
  必要变异信息，不带病例身份。当前不做该集成。
- 真正补剪接/非编码证据，优先建议 RNA-seq 或 minigene，并在未覆盖清单中写清。

## 七、证据边界（不可越级）

1. SpliceAI、CADD/REVEL 等预测属计算证据，不能替代 PS3；具体阈值按当前
   `gene-variant-pathogenicity` 与适用 VCEP，不能自行把分数换算成强证据。
2. 计算模型提示剪接/表达改变时，下一步是 RNA-seq/minigene，而不是在报告里写
   “已证实影响剪接”。
3. 仅靠 WES/WGS 读深提示的 CNV、普通 WES 未覆盖的深内含子、重复扩增/UPD/低比例
   嵌合等，必须进入「本次未覆盖清单」并附补充检测方向。
4. **覆盖门**：阴性/不确定只能写“在 X 数据、Y 区域、Z 条件下未发现”，不能写“排除”。
