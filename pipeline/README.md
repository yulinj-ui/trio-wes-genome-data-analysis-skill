# 家系 WES/WGS 遗传分析流水线

FASTQ → 比对 → 联合 call → 注释 → 表型驱动的 AD/AR-复合杂合/XL 筛选 → 排序 → ACMG 致病性判读 → 中文报告。
支持 trio（父+母+先证者）、quad（父+母+两个子代，复发病例）、singleton（仅先证者）三种家系规模（`FAMILY_MODE`）。

## 分工：Claude = 编排者 + 判读者（不亲自算比对）
- **计算层（01–05）**：标准生信工具（bwa-mem2/GATK/**snpEff+SnpSift**/ANNOVAR/slivar/somalier），Claude 写脚本+调度+报错自愈
  - 注：注释原设计用 VEP，但 **VEP 在 Apple Silicon(arm64) 启动段错误，已彻底弃用**，改用 arm64 原生的 snpEff+SnpSift（基因后果+ClinVar）+ **ANNOVAR-dbNSFP 4.7a**（CADD/REVEL/AlphaMissense）+ **SpliceAI 预计算 VCF**（剪接）
- **判读层（06）**：Claude + 技能 `gene-variant-pathogenicity` / `franklin-variant-lookup` / `prenatal-report-interpreter` 做排序、ACMG、报告

## ⛔ 硬件门槛与双机分工（换机器前必读）

**比对与变异检测需要 ≥32GB 物理内存，这是硬门槛。** bwa-mem2 的 GRCh38 索引本身就要 **16.3GB** 常驻
（`.bwt.2bit.64` 10.1G + `.0123` 6.2G），叠加 fastp/sort/GATK 堆后 32GB 才够用。
**内存不足不会报错，只会持续 swap → 表现为「极慢甚至跑不动」**，调 `THREADS`/`MAXMEM_GB` 解决不了。
> 📌 2026-07-28 在一台 **16GB Mac mini** 上实测：conda 环境能装完，比对根本无法开始。已据此加内存守卫。

| 阶段 | 脚本 | 内存要求 |
|---|---|---|
| 比对 / 变异检测 | `00b` · `02` · `03` | **≥32GB（必需，脚本会主动拦下）** |
| 注释 / 遗传模型筛选 | `04` · `05` | 8–16GB（ANNOVAR 吃磁盘 I/O 不吃内存） |
| 阶段⑤⑥ 判读 | 无脚本（模型层） | 任何机器（输入仅几 KB–20MB） |

**双机分工**：参考库和中间产物都在共享外置盘上，两台机器可以接力——
**计算机**（≥32GB）跑 `00`→`05`；**判读机**（16GB 够用）只读盘上的 `results/candidates/*.tsv` 和
`trio.annot.vcf.gz` 做阶段⑤⑥，**不需要装 conda 环境，也不需要参考库**。

**计算资源已自适应**：`config.sh` 按 `sysctl hw.memsize`（macOS）或 `/proc/meminfo`（Linux/容器）与核数自动算 `THREADS`、`MAXMEM_GB`、
`samtools sort` 内存，不再写死某台机器。要手动覆盖就在跑脚本前 `export THREADS=4 MAXMEM_GB=8`。
强行在低内存机上跑：`ALLOW_LOW_MEM=1 bash 02_align.sh father`（后果自负）。

## 存储

参考库 + 中间产物 + 原始测序数据建议全部放外置盘（APFS/ext4，**不要 exFAT**）：
- `$SSD_ROOT/{refs,work,results,logs,tools}` —— refs 为**多病例共享**参考库（~214GB）
- 原始 fastq 放 `$SEQ_DATA_ROOT/<CASE_ID>/raw/`
- 容器内固定挂载为 `/refs`、`/data`、`/out`（见仓库根 README）

## 运行顺序
```bash
cd scripts
cp config.example.sh config.sh   # 按病例修改（config.sh 不进仓库）
bash 00a_preflight.sh         # 开跑前配置断言（每病例第一个跑）
bash 00_setup_env.sh          # 装 miniforge + conda 环境（~15min，唯一装在本机的东西）
bash 01_download_refs.sh      # GRCh38 + bwa-mem2 索引 + known-sites（一次性，数小时）
bash 01b_download_snpeff.sh   # snpEff 库 + ClinVar + slivar-gnomAD（一次性）
bash 01c_download_spliceai.sh # somalier sites + SpliceAI 预计算 VCF（一次性；注意 chr 前缀转换）
bash 00b_detect_datatype.sh   # 抽样判定 WES/WGS → 回填 config.sh 的 ASSAY/CAPTURE_BED
bash 02_align.sh father        # 三样本各跑（≥64GB 才建议并行开三终端，索引占用会×3）
bash 02_align.sh mother
bash 02_align.sh fetus
bash 02b_qc_somalier.sh       # somalier 亲缘/性别/指纹 + VerifyBamID2 母源污染(MCC)
bash 03_call_trio.sh          # 联合 call → trio VCF + PED
bash 03b_denovo_refine.sh     # de novo 后验精修 → hiConf/loConfDeNovo 分层
bash 04_annotate.sh           # snpEff + ANNOVAR-dbNSFP + ClinVar + SpliceAI
bash 05_inheritance_filter.sh # AD/de novo · AR纯合 · AR复合杂合 · XL 候选表
bash 98_sanity_check.sh        # 出报告前量级与 FAMILY_MODE 契约断言，FAIL 禁止出报告
bash 99_manifest.sh           # 生成溯源清单 manifest.json（每次跑完/重跑后都要更新）
# 06：回到 Claude 对话，按 06_interpret_with_claude.md 做排序+ACMG+报告
# 07_benchmark_giab.sh：GIAB HG002 trio 基准，仅换机/改流程后做临床级验证时跑
```
> **换新病例只改 `config.sh` 的 CASE_ID / FAMILY_MODE 与第 2–6 节**：数据路径、样本 ID、性别、ASSAY、panel/HPO。
> 第 0 节（计算资源）自适应、第 1 节（参考库路径）跨病例共用，用环境变量覆盖即可。

## 新病例开跑前的四件确认事
1. **这台机器内存够不够**（`sysctl -n hw.memsize`）——<32GB 就别从 fastq 开始跑，见上面「硬件门槛」。
2. **数据↔个体对应**——每份 fastq 分别是谁、哪一次妊娠，**必须书面确认，不能靠文件夹名推断**
   （历史教训：目录名写着"第一胎"，却被默认当成当前妊娠，大半程分析对象搞错）。
3. **WES vs WGS**（`00b`）——决定磁盘方案与是否需 CAPTURE_BED；顺带回填 `ASSAY`。
4. **胎儿性别**——`02b` 的 somalier 判定（或 `03` 后看 chrY 覆盖）回填 `SEX_FETUS`，XL 分析必需。
   另：**捕获 kit 的 target.bed** 若测序公司能提供，填入 `CAPTURE_BED` 让 WES on-target 更准。

## 预估耗时（WES trio，M1 Max/64GB 实测）
环境+参考下载 半天（一次性）｜比对 3×约1–2h｜call+注释+筛选 约1–2h。首次全程约 1 个工作日。
> 32GB 机器请串行跑 `02`，总时长约 ×1.5；<32GB 机器跑不了这一段（见「硬件门槛」）。

## 合规与免责
本流程为科研/临床辅助分析，所有变异结论须经**有资质实验室**复核与遗传咨询后方可用于临床决策；
致病性判读遵循 ACMG/AMP 指南，报告须显式声明分析盲区（见 `06` 表）。

## 收口脚本的三模式回归夹具

`98_sanity_check.sh` / `99_manifest.sh` 已支持 Trio / Quad / Singleton：
`98` 检查注释/候选文件前缀、VCF 样本数与模式一致性（Singleton 恰为先证者、Quad
必须有自己的 six-pair 文件），不再把 `trio.*`、父母 PED、somalier 或 de novo
强套给 Singleton；`99` 按模式写样本与 MCC，缺对照写明确状态而不是已评估阴性。

```bash
python3 -m unittest discover -s pipeline/tests -v
```

回归夹具全部在临时目录合成（不读真实病例，不依赖 conda 或实际 bcftools）。模式/清单
15 项 + CNV 门控 6 项 + WES 覆盖提示 5 项 + WGS Delly 5 项 + 技能同步检查 3 项 = **34 项**；模式部分覆盖三模式 WES 正例、WGS 下 Trio/Quad/Singleton 的 3,100,000 行量级正例、
“标 WGS 但只有 WES 数量仍 FAIL”的阈值反例、Singleton 三样本/残留父母 ID 拒绝、
Quad 错用旧 `trio.pairs.tsv`、Trio 配对不足、非法模式/VCF_PREFIX、manifest 字段与
残留 Trio 产物隔离。WGS 大计数由测试桩流式生成而不写大文件；真实 WGS 的检测质量
和性能仍需真实数据验证。详见 `pipeline/tests/README.md`。这些是收口契约测试，
不替代真实数据的端到端验证。

## 临床辅助定位：CNV 证据必须先过门控

典型单个家系 WES 没有同捕获批次正常对照时，外显子深度只作有限筛查，
不能独立确诊或写阴性。`cnv_candidates.tsv` 先跑：

```bash
python3 scripts/cnv_evidence_gate.py \
  --input "$RESULTDIR/cnv/cnv_candidates.tsv" --outdir "$RESULTDIR/cnv"
```

只有 `cnv_confirmed_for_acmg.tsv` 的 `confirmed_by_orthogonal` 行可进正式 CNV
五段式评分；`screen_positive_unconfirmed` 只留专业版待验证候选（未确认没有
分级/诊断效力），`not_callable`/`no_screen_signal_under_limitations` 不能写
“已排除 CNV”。已有 CMA 阳性病例只能作跨批阳性对照，不能证明阈值已校准。
AlphaGenome 不进入临床报告证据链；详见技能 `references/cnv-sv-and-alphagenome.md`。
`test_cnv_evidence_gate.py` 覆盖 6 项门控合同，不代表实际 CNV 检出灵敏度。

## WES 候选基因外显子覆盖提示（无同批 PoN）

`wes_exon_coverage_hint.py` 不输出 CNV 阴性或确诊：

1. `prepare --refgene ... --genes-file ... --out-bed ...`：按候选基因从
   ANNOVAR hg38 refGene 取 CDS 最长转录本，写 `GENE|E###` 的 4 列外显子 BED。
2. 每样本用 `mosdepth --no-per-base --by <candidate_bed> <prefix> <final.cram>` 产出
   `coverage/<SID>.regions.bed.gz`。
3. `scan --case-id ... --family-mode trio|quad|singleton --coverage-dir ... --outdir ...`
   加对应角色 `--proband/--mother/--father/--sibling`。它按样本内常染色体中位深度
   归一化，只在同一基因内找**连续 ≥2 个**同向超阈外显子，给
   `screen_positive_unconfirmed`；单外显子和低覆盖分别进入“未筛到/不可评估”，不冒充阴性。

输出 `wes_cnv_candidates.tsv`（可再进 CNV gate）、`wes_exon_metrics.tsv`、
`wes_gene_summary.tsv`、`wes_hint_summary.json`。默认 `--screen-low 0.65` /
`--screen-high 1.35` 是可覆盖的**未校准筛查参数**，不是临床 cutoff；X/Y 跳过。
Trio/Quad 的 `family_observation` 仅记录同向信号是否见于其他样本，不等于遗传或确诊。
测试 `test_wes_exon_coverage_hint.py` 用合成 refGene+mosdepth 表验证这些契约。

## WGS Delly 2.6 封装

```bash
bash scripts/wgs_delly_wrapper.sh all       # 或 sr / cnv
```

必须 `ASSAY=WGS`。按 `all_sample_ids` 传所有 `$WORKDIR/<ID>/<ID>.final.cram`：
`delly sr`（2.6 的 SV 发现命令，旧 `delly call` 已不存在）→ `delly filter -f germline -p`，
每样本 `delly cnv -m germline` → 同样的 PASS 过滤。`DELLY_EXCLUDE_BED` 可传 `-x` 排除区；
没有时须注明未做 mask。封装自动调用 `delly_to_cnv_candidates.py`，产出
`wgs_delly_sv_candidates.tsv`（所有 SV 类型供审阅）和
`wgs_delly_cnv_candidates.tsv`（仅常染色体 PASS DEL/DUP 且有 alt carrier，全部
`screen_positive_unconfirmed`），并自动运行 `cnv_evidence_gate.py`（confirmed 必为 0，
除非以后补正交确认）。X/Y CNV 在此版默认跳过；raw VCF/BCF 仍保留。真实 WGS 的
调用质量、性能和阳性率尚未验证，测试只验证命令/转换/门控契约。
