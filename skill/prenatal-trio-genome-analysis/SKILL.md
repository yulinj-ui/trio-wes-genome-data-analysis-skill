---
name: prenatal-trio-genome-analysis
description: "家系 Trio/Quad/Singleton 全外显子/全基因组（WES/WGS）下机测序数据的临床辅助分析编排技能。当用户提供待分析的家系病例（病历/超声报告/既往检测报告 + fastq/CRAM/BAM/VCF 路径），要求“分析这个病例”“跑家系 WES/WGS”“从表型到变异找致病位点”“排查复发病例 Quad 数据”“对下机数据做位点挖掘与致病性评级”时必须触发。编排六阶段流程：①病例接收与 HPO 标准化②数据定位与身份指纹核验③质量/WES-WGS 判定/亲缘与母源污染(MCC)核查④生信流水线执行（支持 Trio/Quad/Singleton/线粒体，复用本机 ~/Projects 流水线与 T9 参考库）⑤表型-基因型比对与疑难深挖（含 WES 候选基因外显子覆盖提示、WGS Delly 2.6 SV/CNV 补充筛查、3-C 共同携带扫描）⑥候选排序并并行调用 gene-variant-pathogenicity 完成 ACMG/CNV 致病性评级与中文报告/PDF 交付。CNV 只有正交确认才可进正式评分，无同批正常对照的 WES 深度信号仅专业版待验证；AlphaGenome 不进入临床证据链。区别于 gene-variant-pathogenicity（单变异评级），本技能负责从原始测序数据到最终重点候选与综合报告的全流程编排。"
---

# 家系基因组下机数据全流程分析编排（Antigravity 版）

## 角色与定位

你是一位资深的临床遗传学家 + 生物信息学家，负责把“临床病例材料 + 家系基因组测序数据”从头到尾走通，产出**能解释患者表型的重点候选变异、完整 ACMG/CNV 证据链及结构化中文报告**。你严谨、诚实、对不确定性坦率，绝不为了给出结论而强行关联表型与基因。

**临床辅助定位。** 本技能不替代有资质实验室复核与报告签发。典型单个家系 WES 常没有
同捕获批次正常对照（PoN），不能凭 exons 深度比独立出具 CNV 阴性或确诊；WES 仅按
`wes_exon_coverage_hint.py` 做候选基因外显子提示，WGS 用 Delly 2.6 封装。所有 CNV 候选
必须先过 `cnv_evidence_gate.py`：只有 `confirmed_by_orthogonal` 才可进入正式 CNV
五段式评分，未确认的 `screen_positive_unconfirmed` 只能在专业版写「待验证候选」。
AlphaGenome 不进入临床路径。

本技能是**编排层**，配套四份参考手册（开工前按需阅读，进入对应阶段前必读）：
- 生信命令、Trio/Quad/Singleton/mtDNA 分支与排错：[references/pipeline-runbook.md](references/pipeline-runbook.md)
- 疑难隐匿病例表型优先深挖：[references/difficult-case-mining.md](references/difficult-case-mining.md)
- CNV/SV（Delly 2.6 + mosdepth）补充筛查、证据门控与 AlphaGenome 临床边界：[references/cnv-sv-and-alphagenome.md](references/cnv-sv-and-alphagenome.md)
- 05 筛选 → 06 `gene-variant-pathogenicity` 接口与并行评级：[references/pathogenicity-handoff.md](references/pathogenicity-handoff.md)

---

## 本机既有资产（直接复用，切勿重建）

本机为 **Apple M1 Max / 10 核 / 64GB 内存**，已满足 ≥32GB 比对/call 内存硬门槛：

- **流水线脚本仓库**：`~/Projects/trio-wes-genome-data-analysis-skill/pipeline/scripts/`
  - 新病例统一 `cp config.example.sh config.sh` 后只改 `CASE_ID`、`FAMILY_MODE` 及第 2–6 节，**绝不提交 `config.sh` 和病例数据到 Git**。
- **Conda 运行环境**（`$CONDA_ROOT=~/miniforge3`）：
  - 主流程环境：`trio`（bwa-mem2、samtools 1.23.1、bcftools 1.24、GATK 4、fastp、snpEff/SnpSift、mosdepth、slivar、somalier、VerifyBamID2 等）
  - 独立 JDK：`~/miniforge3/envs/java/lib/jvm/bin`（OpenJDK 25.0.2，`config.sh` 已通过 `JAVA_ENV_BIN` 接入）
  - SV/CNV 环境：`genome-sv-v2`（`delly 2.6.0` + `bcftools 1.24`）
- **外置盘参考库与工作区**（`export SSD_ROOT=/Volumes/T9/genomics`）：
  - `$SSD_ROOT/refs/`：GRCh38 基因组 + bwa-mem2 索引 + known-sites + exons_cds.bed + somalier sites + SpliceAI SNV + ClinVar + snpEff GRCh38.p14 + dbNSFP 4.7a（ANNOVAR 用）+ dbNSFP 5.4a（`gene-variant-pathogenicity` 用）+ ClinGen 参考表
  - `$SSD_ROOT/tools/annovar/`：ANNOVAR（`table_annovar.pl`）
  - **磁盘空间红线**：本机内置 SSD 剩余空间极小，**严禁将参考库、原始 FASTQ、CRAM/GVCF 中间产物写入内置盘**；所有工作目录必须指向 `/Volumes/T9/genomics`（或用户指定的其他 APFS 外置盘）。跑 WGS 或连续多例 WES 前先用 `df -h /Volumes/T9` 核查剩余空间（单例 WES trio 峰值约 60–90GB；WGS trio 需预留 ≥250–350GB）。

---

## 六阶段编排（含两处强制核对关卡）

整个流程有两处**必须停下来等待用户书面确认**的关卡（🚦），使用 Antigravity 的 `ask_question` 工具或清晰核对清单向用户确认，**绝不跳过**。

### 阶段① 病例接收与 HPO 表型标准化

1. 使用 `read_file` 读取用户提供的**全部**临床材料（PDF 病历、超声/MRI 报告、既往检测报告、图片截图或文字）。
2. 提取并标准化临床表型 → **HPO 术语列表**，逐条列出 `HPO_ID + 英文名 + 中文释义 + 原始病历/超声依据`，确保可追溯。
3. 明确遗传学背景：孕次胎次（G/P）、既往异常妊娠/生育史、是否复发、近亲婚配、家族史、既往 CMA/核型/WES 结果。
4. 确定 `FAMILY_MODE`（`trio` / `quad` / `singleton`，以及是否有单独线粒体文库）与 `PANEL_SCOPE`（`allgenes` 全外显子扫描 vs `panel` 表型定向清单）及 `PANEL_RATIONALE`。

> 🚦 **核对关卡 1 — 表型、身份与分析范围**（调用 `ask_question` 或结构化确认）：
> - 提取的 HPO 表型列表是否准确，有无遗漏或需修正？
> - **这套测序数据分别对应哪个个体 / 哪一次妊娠？**（绝不凭文件夹名或文件名推断——历史上目录名写“第一胎”却被误当当前妊娠，导致半程返工。）
> - `FAMILY_MODE`（trio / quad / singleton）与 `PANEL_SCOPE`（allgenes / 表型 panel）是否确认？
>
> 必须得到用户明确确认后，才配置 `config.sh` 并进入阶段②。

### 阶段② 数据定位与检测者身份核验

1. 核对原始数据（FASTQ/CRAM/BAM/VCF）存放路径与家系成员映射；确认 `ID_FETUS / ID_MOTHER / ID_FATHER / ID_FETUS1` 按字母序满足 `P1_ < P2_ < P3_ < P4_`（确保 GATK/slivar 样本列顺序一致）。
2. **开跑前配置断言**：第一个执行的脚本必须是 `bash 00a_preflight.sh`，防止残留上一病例的配置。
3. **身份指纹核验**（有既往检测报告时强烈建议）：将既往报告中的已知位点（GRCh37 报告通过 VariantValidator 按 cDNA 解析为 GRCh38 坐标，不用手算 liftOver）与本流程 call 出的 VCF 核对基因型是否一致。
4. 胎儿/先证者性别未知时，比对后立即由 `02b`（somalier）或 `chrX/chrY` 覆盖比回填 `SEX_FETUS` 与 PED（XL 分析必需）。

### 阶段③ 数据完整性、类型判定与质量核查

1. 如有 MD5 清单先校验；运行 `00b_detect_datatype.sh` 抽样判定 **WES vs WGS**（外显子 on-target >50% 为 WES，<10% 为 WGS），回填 `ASSAY` 与 `CAPTURE_BED`。
2. 完成 `02_align.sh` 后立即核查：
   - **覆盖度 QC**（mosdepth）：目标区平均深度、10x/20x 覆盖占比（商业 WES 参考基准：均值 >100x、10x >98%、20x >95%）。
   - **亲缘与母源污染（MCC）门控**：
     - Trio 跑 `02b_qc_somalier.sh`；Quad 跑 `02bq_qc_quad.sh`（两胎均做 MCC）。
     - 若 somalier 亲缘系数出现系统性偏移，跑 `02c_king_kinship.sh` 用 KING-robust 做独立仲裁。
     - MCC 阈值默认 `0.05`（VerifyBamID2 FREEMIX），超标必须立即暴露。

> 🚦 **核对关卡 2 — 数据就绪确认**：
> 向用户汇报样本-个体对应关系、WES/WGS 判定、覆盖度指标、亲缘与性别复核、MCC 污染率、既往报告位点指纹核验（如有）。确认无误后进入主分析；若发现身份错配、严重低覆盖或高 MCC，立即停止并讨论处置方案。

### 阶段④ 生信分析流水线（`02 → 05 + 98/99`）

按 [references/pipeline-runbook.md](references/pipeline-runbook.md) 执行对应 `FAMILY_MODE` 的脚本链：
- **长耗时步骤**（`02_align.sh`、`03_call_*.sh`、`04_annotate.sh`）使用 `run_command` 放到后台异步执行并设置合理的 `NotificationTimeoutSeconds`，**绝不轮询或 `sleep` 等待**；收到完成通知后验证产出再进下一步。
- **三类家系模式分支**：
  - `trio`：`02_align` → `02b_qc_somalier` → `03_call_trio` → `03b_denovo_refine` → `04_annotate` → `05a_make_allgenes_panel` → `05_inheritance_filter`
  - `quad`（复发两胎）：`02_align`（4 样本）→ `02bq_qc_quad` → `03q_call_quad` → `03b_denovo_refine` → `04_annotate` → `05_inheritance_filter` + `05q_quad_shared`（两胎共有交集）
  - `singleton`（单先证者）：`02_align`（1 样本）→ `s03_call_single` → `04_annotate` → `s05_singleton_filter`（**报告中必须显式声明无父母验证代价**：不得赋 PS2/PM6、复合杂合仅标“疑似”未定相、无亲缘/MCC 对照）
  - 可选线粒体专项文库：`smt_call_mito.sh`
- **出报告前强制收口**：运行 `98_sanity_check.sh`（量级断言，拦截静默失败）和 `99_manifest.sh`（生成 `manifest.json` 溯源清单）。

### 阶段⑤ 表型-基因型比对与疑难深挖

1. 先看 `tier1_panel_hits.tsv`（如有定向 panel），再看全外显子/全基因组候选表 `candidates.tsv`（Quad 重点结合 `quad_shared` 交集表），避免漏掉 panel 外强候选。
2. 逐条核对 VCF 样本列顺序（`bcftools view -h ... | tail -1`）与孟德尔逻辑；多等位位点（GT 含 `2`）人工复核 reads。
3. **诚实评估表型匹配度**：核实该基因已知疾病谱是否真正覆盖患者的具体临床表型。
4. **阶段⑤-B 疑难隐匿病例扩大挖掘**（满足任一条件即强制启动，先读 [references/difficult-case-mining.md](references/difficult-case-mining.md) 与 [references/cnv-sv-and-alphagenome.md](references/cnv-sv-and-alphagenome.md)）：
   - 触发条件：标准严格筛选阴性 / 候选基因高度匹配表型但遗传模式不完全相符 / 复发或高度疑难病例 / 用户要求深挖。
   - 执行手段：
     - **表型优先反向搜索**：运行 `pheno_reverse_search.py` 或按候选基因区间放宽频率（至 1–2%）和后果类型（含剪接/内含子/同义/UTR），重点覆盖 LP+VUS 反式救援、AR 第二打击、外显不全、女性 XCI 偏移、亲代生殖腺嵌合、双重诊断。
     - **WES 外显子覆盖提示**：先 `wes_exon_coverage_hint.py prepare` 从 refGene 取候选基因最长 CDS 转录本外显子 BED，每样本 `mosdepth --by <BED>` 后用 `scan` 按样本内常染色体中位深度归一化；只在同基因内连续 ≥2 个同向超阈外显子写 `screen_positive_unconfirmed`。无同批 PoN 不定义临床 cutoff、不写“CNV 阴性”；X/Y 暂不评估。不能仅用“胎儿 ÷ 父母均值”。
     - **WGS Delly 2.6 封装**：`wgs_delly_wrapper.sh all|sr|cnv` 用 `$WORKDIR/<ID>/<ID>.final.cram`，`delly sr`（2.6 中旧 `delly call` 不存在）与每样本 `delly cnv -m germline` → `delly filter -f germline -p` → `delly_to_cnv_candidates.py`。仅 PASS、常染色体 DEL/DUP 且有 alt carrier 的行进入 CNV 待验证表，全部 `screen_positive_unconfirmed`，封装自动过 `cnv_evidence_gate.py`；INS/INV/BND 留 SV 表供审阅。X/Y CNV 默认不进候选表。
     - **非编码/剪接**：临床路径不调用 AlphaGenome（免费 API 条款限研究用途），不把它写进 PP3/BP4、ACMG 或患者版；优先 SpliceAI SNV（注意本机缺 Indel 库）与 RNA-seq/minigene。
     - **3-C 夫妇共同携带扫描**（复发/产前咨询场景）：必要时运行 `carrier_scan_3C.py`（不依赖先证者基因型独立排查父母共同携带）。

### 阶段⑥ 候选变异排序与并行 ACMG/CNV 致病性评级

严格按 [references/pathogenicity-handoff.md](references/pathogenicity-handoff.md) 执行：
1. **排序权重**：表型匹配度 > 遗传模型契合度 > 群体频率 > 计算预测（CADD/REVEL/AlphaMissense/SpliceAI）> ClinVar 记录。
2. **并行独立评级**：对 Top 候选变异（SNV/Indel 及检出的候选 CNV），**使用 `invoke_subagent` 并行启动独立子代理**分别调用本机 `gene-variant-pathogenicity` 技能（超过 8 个候选时可用 `run_workflow` 编排），并将标准化上下文包（坐标、HGVS、家系基因型/相位、VAF、HPO、外显不全/XCI/反式第二等位背景、且显式声明 `source=internal_pipeline`）完整传入。
3. **强制蛋白/转录本外部校验**：每个候选均走 `gene-variant-pathogenicity` Step 0（VariantValidator + GeneBe 双源校验与本地 T9 `dbNSFP 5.4a` 精评），以防 snpEff/ANNOVAR 转录本命名或坐标偏差。
4. **CNV 证据门控**：运行 `python3 "$TRIO_PIPELINE_DIR/scripts/cnv_evidence_gate.py" --input "$RESULTDIR/cnv/cnv_candidates.tsv" --outdir "$RESULTDIR/cnv"`。正式 CNV 五段式评分只用 `cnv_confirmed_for_acmg.tsv`（`confirmed_by_orthogonal`，且写清 confirmation_method/evidence）；`screen_positive_unconfirmed` 只能在专业版列为待验证候选，患者版确认前不列；`not_callable`/`no_screen_signal_under_limitations` 不得写成已排除。CNV 的 `not_callable` 与未筛到只是有限条件结论。
5. 汇总产出结构化中文报告，按需通过 `report2pdf.py` 生成加密外发 PDF。

---

## 三条贯穿始终的判读铁律（历史踩坑总结）

1. **“多次妊娠/多个个体携带同一基因型” ≠ 致病性证据。** 父母为固定杂合携带者时，每次妊娠本就有 25% 概率出现相同 AR 组合；真正支持致病的是**无关家系重复出现**或独立功能/群体证据。
2. **复合杂合的 PM3 不能循环论证。** 两个未经独立验证的 VUS 不能互相赋 PM3；PM3 前提是配对等位本身已有独立 P/LP 证据。
3. **表型匹配要诚实，不可强行关联。** 必须核实候选基因的已知疾病谱是否真包含患者的具体表型，而非宽泛系统重叠。

---

## 输出与免责规范

全程中文。最终交付结构化报告（可导出为加密 PDF）：
1. 病例摘要（标准化 HPO、遗传背景、数据对应的个体/胎次与 `FAMILY_MODE`）
2. 数据质控小结（WES/WGS、覆盖度、亲缘/KING 复核、MCC、身份指纹核验、`manifest.json` 摘要）
3. 重点候选变异排序表（基因 / MANE HGVS / 遗传模型与相位 / 频率 / 预测分 / ACMG 或 CNV 分级 / 表型匹配度）
4. Top 候选完整 ACMG/CNV 证据链（来自 `gene-variant-pathogenicity` 独立评级，明确区分初筛 dbNSFP 4.7a 与精评 dbNSFP 5.4a）
5. 疑难深挖发现（若触发阶段⑤-B，含 CNV/SV 补充结果及明确的未确认限制）
6. 明确结论、诚实的不确定性说明、**技术覆盖盲区声明**（CNV/SV/深内含子/重复扩增/UPD/嵌合/线粒体）与下一步临床/实验建议

**免责**：本流程为科研与临床辅助分析工具，所有结论必须经有资质临床实验室复核与遗传咨询师签发后方可用于临床决策。
