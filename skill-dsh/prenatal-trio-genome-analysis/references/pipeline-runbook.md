# 生信流水线运行手册(阶段③④用)

> 配套脚本在 `${TRIO_PIPELINE_DIR}/scripts/`(路径由 config.sh / 环境变量指定,不写死个人机器路径)。
> 本手册是运行顺序 + **已踩坑排错表**。所有坑都已在脚本里修复,新病例直接复用;但重跑/新机器/报错时对照本表能快速定位。
>
> **2026-12-22 已同步** GitHub `yulinj-ui/trio-wes-genome-data-analysis-skill` 的 `2.0.0-agy`
>（commit `d8454d1`）。本节是最新入口；后面的硬件、静默失效、验证和旧病例排错仍然适用。

---

## 先读：v2.0 全模式入口（2026-12-22）

### 路径与当前资产（先现场核对，不把快照当保证）

```bash
export TRIO_PIPELINE_DIR="${TRIO_PIPELINE_DIR:-$HOME/Projects/trio-wes-genome-data-analysis-skill/pipeline}"
export SSD_ROOT="${SSD_ROOT:-/Volumes/T9/genomics}"
cd "$TRIO_PIPELINE_DIR/scripts"
```

- 新病例先复制配置模板，把病例 ID、`FAMILY_MODE`、样本 ID/路径、性别、ASSAY、
  PANEL 与 HPO 填清。**不要覆盖另一个未完结病例的 `config.sh`**；`config.sh` 含病例
  路径且被 `.gitignore` 忽略，绝不提交。
- 2026-12-22 本机巡检：64GB RAM / 10 核；T9 当时剩余约 276GiB；`trio` 环境存在，
  `bcftools 1.24`、`samtools 1.23.1`、`mosdepth 0.3.14`；`genome-sv-v2` 存在，
  `delly 2.6.0`。实际跑前用 `df -h /Volumes/T9` 与配置的 preflight 现查。
- 参考库虽然就在 T9，但 `REFDIR`、`REF_FASTA`、`WORKDIR`、`RESULTDIR` 以经过
  `00a_preflight.sh` 验证的 `config.sh` 为准。T9 当时有 GRCh38 参考、CDS BED、
  somalier sites、SpliceAI SNV、dbNSFP 4.7a（ANNOVAR 初筛）和 5.4a（精评）。
  **SpliceAI Indel 预计算库在本机缺失**：边界 Indel 不得假设已被 SpliceAI 覆盖。
- `~/Projects/trio-wes-genome-data-analysis-skill` 是本机已同步的上游仓库；
  `config.sh` 是它的本地未跟踪病例配置。DSH 默认 `workspace-write` 时，需先确认
  访问这些路径和运行工具的文件/审批权限；不能在无权限时伪造运行结果。

### 所有模式的前两步

```bash
bash 00a_preflight.sh          # 必须第一个跑：意图声明、配置残留、样本/资产/资源
bash 00b_detect_datatype.sh   # 抽样判 WES/WGS；将结果回填 ASSAY/CAPTURE_BED
```

核对关卡 1/2 与 `FAMILY_MODE`、`PANEL_SCOPE` 的确认仍按 `SKILL.md`；先用
`read` 读完全部临床材料并把样本-个体-胎次映射给用户书面确认。

### 模式 A：Trio

`02_align.sh father|mother|fetus` → `02b_qc_somalier.sh` → `03_call_trio.sh`
→ `03b_denovo_refine.sh` → `04_annotate.sh` → `05a_make_allgenes_panel.sh`
→ `05_inheritance_filter.sh` → `98_sanity_check.sh` → `99_manifest.sh`。

- 比对/call 长任务用 DSH `bash` 的 `run_in_background: true` 启动，记录 job id；
  收到完成通知并看 `job_output`、验证真实产物后再走下一步，不 `sleep`/轮询。
- `02_align.sh` 在 64GB 上最多约并行两个样本；三个 bwa 索引同时常驻可能吃满内存。
- somalier relatedness 系统性偏移时跑 `02c_king_kinship.sh`；98 的两段式门控
  并不允许手工放行。报告须写明 somalier 触发、KING 仲裁及结果。

### 模式 B：Quad（复发两胎/两个患儿）

对 `father`、`mother`、`fetus`、`fetus1` 各跑 `02_align.sh` →
`02bq_qc_quad.sh`（两个子代各做 MCC；必要时 `02c_king_kinship.sh`）→
`03q_call_quad.sh`（产出 `quad.filtered.vcf.gz` 并抽出兼容 trio 的后缀 VCF）
→ `03b_denovo_refine.sh` → `04_annotate.sh` → `05_inheritance_filter.sh`
→ `05q_quad_shared.sh`（两胎共有/亲代不共有等六模型、表型反向搜索、3-C）
→ `98_sanity_check.sh` → `99_manifest.sh`。

- 样本 ID 字母序必须满足先证者 < 母 < 父 < 第二子代（如 P1_/P2_/P3_/P4_），
  否则 05 的硬编码索引会把基因型张冠李戴。产物必须回原始 reads 复核。
- **两胎共有不等于致病**：它只是缩小范围的交集；同对父母的重复传递不能当
  PS4/PP1 的独立证据。重点检查共有 de novo 是否来自低 VAF 亲代嵌合或伪影。

### 模式 C：Singleton（仅先证者）

配置 `FAMILY_MODE=singleton`，把父母 ID/FQ 槽位和 `ID_FETUS1` 置空；
`VCF_PREFIX=proband`。顺序：`02_align.sh fetus` → `s03_call_single.sh`
→ `04_annotate.sh` → `s05_singleton_filter.sh`。

- **硬限制**：无父母对照，不得赋 PS2/PM6；同基因两个杂合只能“疑似复合杂合、
  未定相”，不得赋已定相 PM3；无 trio 亲缘与 MCC 对照；必须在报告中声明。
- **本机 2026-12-22 已修复并测试 Singleton 收口**：`98_sanity_check.sh` 读取
  `proband.filtered.vcf.gz` / `proband.annot.vcf.gz`，强制主 VCF 恰好 1 个样本且
  父母/第二子代槽位为空，跳过 somalier/PED/de novo 门并以 WARN 说明证据边界；
  `99_manifest.sh` 只写 proband 映射，`mcc_status` 写
  `not_applicable_singleton_no_parental_control`，不读取残留 `trio.*` 或 MCC 文件。
  Singleton 仍应跑完 `98` 和 `99`，仍不得赋 PS2/PM6、不得声称亲缘或 MCC 已验证。
- 同时修正 Quad 的收口：`98` 读取 `qc/somalier_quad/quad.pairs.tsv`（不得误用旧的
  trio pairs），`99` 写入 sibling 映射和 `sibling_FREEMIX`。全量回归测试（34 项：模式/清单 15、CNV 门控 6、WES 提示 5、WGS Delly 5、技能同步 3）：

  ```bash
  cd "$(dirname "$TRIO_PIPELINE_DIR")"   # TRIO_PIPELINE_DIR=.../pipeline
  python3 -m unittest discover -s pipeline/tests -v
  ```

- **WGS 不被 WES 阈值误拦（2026-12-22 补测）**：`ASSAY=WGS` 下 Trio / Quad /
  Singleton 均以 3,100,000 条逻辑合成记录通过 `98` 的 3,000,000–8,000,000 区间；
  同样标 `WGS` 但只有 20,005 条仍须 FAIL，证明不是放宽了所有阈值。WGS 测试桩
  按 `FINALIZATION_LOGICAL_ROWS` 流式生成行，不写数百 MB 文件；真实 WGS 的变异
  call 质量、性能与数据库查询仍须真数据验证。`98` 已把注释 VCF 的多个计数合并为
  一次 `awk` 扫描，避免 WGS 全表重复读五遍。

### 可选：线粒体专项文库

仅当交付了单独 mtDNA 富集文库时，填 `FQ_MITO_R1/R2` 后跑 `smt_call_mito.sh`。
普通 WES 的 off-target 覆盖不能等同线粒体专项测序。报告应写清：未做
shifted-reference 两遍法、<1–2% 低异质性/NUMT 残余和大片段 mtDNA 缺失的限制。

### 收口与依赖

- Trio/Quad/Singleton 在报告前都运行 `98_sanity_check.sh` 与 `99_manifest.sh`；
  任何门控 FAIL 都不能删报告中的限制或手工绕过。Singleton 没有父母对照是证据边界，
  不是脚本失败，也不能把它写成已验证。
- 阶段⑤-B 的 CNV/SV 与跳过旧 `CNV 前提` 的边界见
  [cnv-sv-and-alphagenome.md](cnv-sv-and-alphagenome.md)；5→6 交接见
  [pathogenicity-handoff.md](pathogenicity-handoff.md)。
- `report2pdf.py` 在 `$TRIO_PIPELINE_DIR/scripts/`；DSH 的 PDF 沙箱限制见 `SKILL.md`。

---

## ⛔ 步骤 0:硬件门槛(换机器/新机器上第一件要确认的事)

**在建议用户"跑一下比对"之前,必须先确认这台机器的物理内存。** 这是硬门槛,不是性能偏好问题。

| 阶段 | 脚本 | 物理内存要求 | 依据 |
|---|---|---|---|
| **比对 / 变异检测** | `00b` · `02` · `03` | **≥32GB(必需)** | bwa-mem2 的 GRCh38 索引常驻 **16.3GB**(`.bwt.2bit.64` 10.1G + `.0123` 6.2G),再叠加 fastp/samtools sort/GATK 堆 |
| 注释 / 遗传模型筛选 | `04` · `05` | 8–16GB 可用 | snpEff 需 4GB+ Java 堆;ANNOVAR 走 88GB 明文的**磁盘 seek**,吃 I/O 不吃内存 |
| **阶段⑤⑥ 判读** | 无脚本(模型层) | **任何机器** | 输入是 `candidates.tsv`(几 KB)与 `trio.annot.vcf.gz`(~20MB) |

- **低于 32GB 会怎样**:不会报错,只会持续 swap → 表现为"极慢甚至跑不动"。**2026-07-28 在一台 16GB Mac mini 上实测:环境装完了,比对根本没法开始。** 调 `THREADS`/`MAXMEM_GB` 解决不了——索引本身就大于物理内存。
- **脚本已内置守卫**:`config.sh` 定义 `require_compute_mem()`,`00b`/`02`/`03` 开头即调用,内存不足直接退出并说明原因(强行跑:`ALLOW_LOW_MEM=1 bash 02_align.sh ...`)。`THREADS`/`MAXMEM_GB`/`samtools sort` 内存现按 `sysctl hw.memsize` 与核数自适应,不再写死。
- **并行开三个终端跑 `02`** 会让 bwa-mem2 索引占用 ×3(≈49GB),**仅在 ≥64GB 机器上这么做**;32GB 机器请串行。

### 双机分工(一台大内存机 + 一台小内存机时的正确用法)

参考库与中间产物都在共享外置盘上,所以两台机器可以接力,**不必把什么都堆在一台上**:

| 角色 | 机器 | 干什么 | 需要什么 |
|---|---|---|---|
| **计算机** | ≥32GB(本项目为 M1 Max/64GB) | `00`→`05` 全流程 | 外置盘挂载 + conda 环境 `trio` |
| **判读机** | 任意(16GB 够用) | 阶段⑤⑥:表型比对、候选排序、ACMG 判读、写报告 | 只需读外置盘上的 `results/candidates/*.tsv` 与 `trio.annot.vcf.gz` |

判读机上**不需要**装 conda 环境,也不需要参考库——阶段⑤⑥ 是模型推理层,不跑生信工具。若判读中途需要回查某个位点的原始 reads(如查亲代低 VAF 嵌合),那一步得回到计算机上做(需要 CRAM + 参考)。

---

## 运行顺序

| 步骤 | 脚本 | 作用 | 一次性? |
|---|---|---|---|
| **0a** | **`00a_preflight.sh`** | **★新病例第一个跑**。打印本次病例配置全貌并逐项断言：病例隔离、残留检测(结果目录里是否躺着别人的 VCF)、fastq 六件套、**PANEL_SCOPE 声明 vs 实际**、JDK、参考资产、内存、磁盘 | 每病例 |
| **98** | **`98_sanity_check.sh`** | **★出报告前必跑**。对每一步产物做**量级断言**：样本身份与列顺序、变异总数、亲缘门产物、注释链各环非零、**候选表量级与 PANEL_SCOPE 一致性**、de novo 数 | 每病例 |
| **05a** | **`05a_make_allgenes_panel.sh`** | 取消 panel 分层时，从**本病例**的 annot VCF 现场生成全基因清单（禁止跨病例复用） | 每病例 |
| 0 | `00_setup_env.sh` | 装 miniforge + conda 环境 `trio`(含 **somalier**、SpliceAI/预计算注释工具) | ✅ 一次性 |
| 1 | `01_download_refs.sh` | GRCh38 + bwa-mem2 索引 + known-sites + CDS bed | ✅ 一次性 |
| 1b | `01b_download_snpeff.sh` | snpEff 库 + ClinVar + slivar-gnomAD(+dbNSFP 需手填链接) | ✅ 一次性 |
| 1c | `01c_download_spliceai.sh` | **SpliceAI 预计算 SNV+indel VCF**(GRCh38)+ somalier sites.vcf | ✅ 一次性 |
| 0b | `00b_detect_datatype.sh` | 抽样比对判 WES/WGS | 每病例 |
| 2 | `02_align.sh father\|mother\|fetus` | fastp→bwa-mem2→标记重复→BQSR→CRAM | 每病例(每样本) |
| 2b | `02b_qc_somalier.sh` | **somalier extract×3→relate**(亲缘/性别/祖源/指纹)+ **MCC 母源污染评估**(VerifyBamID2 / 母纯合-胎参考位点 alt 检查) | 每病例 |
| 3 | `03_call_trio.sh` | HaplotypeCaller×3(`-ERC GVCF`)→GenotypeGVCFs 联合定型→硬过滤→PED | 每病例 |
| 3b | `03b_denovo_refine.sh` | **CalculateGenotypePosteriors(带 PED)→ VariantAnnotator PossibleDeNovo**,输出高/低置信 de novo 分层 | 每病例 |
| 4 | `04_annotate.sh` | snpEff + **ANNOVAR-dbNSFP(4.7a)** + SnpSift-ClinVar + **SpliceAI 预计算 VCF(有则注释,无则跳过)** | 每病例 |
| 5 | `05_inheritance_filter.sh` | AD/de novo(用 3b 的 hi/lo-conf)·AR纯合·AR复合杂合·XL 筛选 + panel 分层 | 每病例 |

**新病例只改 `config.sh` 里第 2–4 节**(文件内已用醒目分隔线标出):`SEQ_DATA_ROOT`/`DATA_ROOT` + 样本路径(FQ_*)、样本 ID、SEX_*、ASSAY/CAPTURE_BED、PANEL_FILE、HPO_FILE、`MCC_THRESHOLD`。**第 0 节(计算资源)现已自适应本机,不要手改;第 1 节(REFDIR 等参考库路径)与 conda 环境跨病例共用,不动。**

> ⚠️ **原始测序数据统一放外置盘**（本机旧路径曾为 `/Volumes/T9/基因测序数据/`；当前以 config 的 `SEQ_DATA_ROOT`/`DATA_ROOT` 为准）。曾因数据搬家而 `DATA_ROOT` 没跟着改，导致 `02` 一启动就找不到 fastq。`config.sh` 的 `require_fastq()` 会按 `FAMILY_MODE` 校验 Trio 6 个 / Quad 8 个 / Singleton 2 个 fastq，**在跑起来之前**就报错。

**长步骤(01 下载、02 比对、03 call)放后台跑 + 挂 Monitor**,零 token;完成/报错自动通知。

---

## 新增步骤操作细节(2b · 3b · 4-SpliceAI · CNV 前提)

### 2b — somalier 一体化 QC + 母源细胞污染(MCC)

一体化 QC(取代分散的手动亲缘/性别/身份):
```
somalier extract -d extracted/ --sites $REFDIR/GRCh38/somalier.sites.GRCh38.vcf.gz -f $REF_FASTA <每个 CRAM>
somalier relate --ped $PED extracted/*.somalier      # 输出亲缘系数、遗传性别、跨样本指纹
```
读 `*.pairs.tsv` 的 relatedness(亲子应 ≈0.5)、`*.samples.tsv` 的推断性别;与既往报告位点指纹一并核验,直接暴露样本互换。

**MCC(产前必做)——主方法 VerifyBamID2 FREEMIX**:
- VerifyBamID2 **自带 GRCh38 资源**(conda 包 `share/verifybamid2-*/resource/`,WES 用 `exome/1000g.phase3.10k.b38.exome...`,WGS 用 `1000g.phase3.100k.b38...`),**无需额外下载,开箱即用**。02b 已按 ASSAY 自动选面板,对胎儿 CRAM 估 FREEMIX。
- ⚠️ **不要用"母1/1且胎0/0信息位点法"**:母纯合 alt 时必传 alt 给孩子,孩子不可能 0/0,这类位点近乎孟德尔冲突、极少(实测仅十几个),不可靠。母子共享半基因组使 trio 基因型法本就难测母源污染,故以 VerifyBamID2(群体频率法)为准。
- 超 `MCC_THRESHOLD`(默认 0.05)→ **WARN**:建议重采/重测;若只能沿用,把该胎儿样本的 **de novo 与低 VAF 结果标注为不可靠**,阶段⑤/⑥须写明,不得据此下阴性结论。
- (实测:本项目胎儿样本 FREEMIX≈0.0026,母源污染可忽略。)

### 3b — de novo 后验精修(压假阳性)

裸孟德尔过滤(0/0,0/0,0/1)会因父母某位点低 GQ/低覆盖造出假 de novo。call 后接:
```
gatk CalculateGenotypePosteriors -V trio.vcf.gz -ped $PED -O trio.pp.vcf.gz     # 家系后验重定型
gatk VariantAnnotator -V trio.pp.vcf.gz -A PossibleDeNovo -ped $PED -O trio.dn.vcf.gz
```
`PossibleDeNovo` 会打 `hiConfDeNovo` / `loConfDeNovo` INFO 标签;05 的 de novo 分支只取 **hiConf** 为主候选,loConf 降级人工复核。confirmed de novo(亲缘已核实)在判读时对应 **PS2**(非 PM6)。

### 4 — SpliceAI 注释(补上原缺口)—— 已实测接入,注意 chr 命名坑

用 GRCh38 预计算 SpliceAI VCF 注释,INFO 字段名为 `SpliceAI`(SnpSift `-info SpliceAI` 与之对上):
```
SnpSift annotate -info SpliceAI $SPLICEAI_SNV_VCF   trio.vcf   > tmp
SnpSift annotate -info SpliceAI $SPLICEAI_INDEL_VCF tmp | bgzip > trio.annot.vcf.gz   # indel 可缺
```
04 脚本已实现:**SNV/indel 各自可选,有哪个注哪个,二者皆无才跳过**(不再要求两个都在)。
下游取 `SpliceAI_DS_max`(字段值 `ALLELE|SYMBOL|DS_AG|DS_AL|DS_DG|DS_DL|...` 的第 3-6 项四个 delta 取最大)做剪接影响二次筛;库未覆盖的深内含子候选再对小范围现算 SpliceAI/Pangolin;dbscSNV 仅剪接区弱兜底。

**⚠️ 染色体命名坑(必看,否则静默失效)**:Ensembl FTP 版 SpliceAI VCF 用**不带 chr 前缀**的名(`14`),而本流水线参考/VCF 用**带 chr**(`chr14`)。命名对不上时 SnpSift **不报错但注释 0 条**(最坑的静默失败)。首次使用须一次性转换:
```
# 生成 1→chr1 … MT→chrM 映射后:
bcftools annotate --rename-chrs chr_map.txt -Oz -o spliceai_scores.masked.snv.hg38.vcf.gz \
  --threads 6 spliceai_scores.masked.snv.ensembl_mane_v1.4.grch38.vcf.gz
tabix -p vcf spliceai_scores.masked.snv.hg38.vcf.gz
```
(~28GB 重写,几分钟;转换后文件名正好对上 config 的 `SPLICEAI_SNV_VCF`。验证:`tabix out.vcf.gz chr14:53951900-53952000` 能查出记录即成功。)

### CNV 前提：临床辅助 + 证据门控（2026-12-22 共识）

典型单个家系 WES 难取得同捕获批次正常对照（PoN）；不能把外显子深度比当独立的
临床 CNV 检出。优先复用已送检的 CMA/CNV-seq。没有 PoN 时，WES 只做
候选基因第二打击提示或决定是否补 CMA，**不定义通用阈值、不写“CNV 阴性”**；
父母深度只辅助来源判断，不能当正常对照。旧版 `<0.65/<0.15/>1.35` 数值不是临床 cutoff。

- **WES 覆盖提示**：`wes_exon_coverage_hint.py prepare` 从 refGene 选候选基因最长的
  CDS 转录本并写外显子 BED；每样本用 `mosdepth --by <bed> --no-per-base` 产出
  `$HINT/coverage/<SID>.regions.bed.gz`；再 `scan` 只输出连续 ≥2 外显子的
  `screen_positive_unconfirmed` 提示。无同批次 PoN 时不是 CNV 检测、不写阴性；
  按 `FAMILY_MODE` 传 proband/mother/father/sibling。完整命令与限制见
  [cnv-sv-and-alphagenome.md](cnv-sv-and-alphagenome.md) 第三节。
- **WGS Delly 2.6**：运行 `bash "$TRIO_PIPELINE_DIR/scripts/wgs_delly_wrapper.sh" all`
  （或 `sr`/`cnv`）。它按 `all_sample_ids` 取 `$WORKDIR/<ID>/<ID>.final.cram`，用
  `delly sr`（旧 `delly call` 在 2.6.0 不存在）/ `delly cnv -m germline`，
  germline PASS 过滤后转为 `screen_positive_unconfirmed`；输出的
  `wgs_delly_cnv_candidates.tsv` 自动过验收门，`gate/` 中 confirmed 必为 0，除非
  后续另填正交确认。X/Y CNV 默认跳过，mappability/exclude 缺失要写限制。
- `delly cnv` 只适用于覆盖较均匀的 WGS，不能直接套用 WES。
- CNV 候选先写入 `$RESULTDIR/cnv/cnv_candidates.tsv`，通过
  `python3 "$TRIO_PIPELINE_DIR/scripts/cnv_evidence_gate.py" --input ... --outdir "$RESULTDIR/cnv"`
  门控。仅 `cnv_confirmed_for_acmg.tsv`（`confirmed_by_orthogonal`，且写了
  confirmation_method/evidence）可进入正式 CNV 五段式评分；未确认的
  `screen_positive_unconfirmed` 只在专业版列为「待验证候选」，患者版确认前不列；
  `not_callable`/`no_screen_signal_under_limitations` 不得写成已排除。
- AlphaGenome 不进入临床证据链；不得写进 ACMG/PP3/患者版。剪接/非编码的功能补充
  优先 RNA-seq/minigene。
- 已有 CMA 阳性病例只能做跨批阳性对照，不能声称阈值已校准/假阳性率已估；
  PKD1 等高同源假基因区 WES-CNV 基本无解，单独说明。

---

## ⛔ 静默失效：本流水线最主要的失败模式（2026-08-06 段沐琛病例一次踩到三个）

**这类失败没有报错信号，因此无法用上面那张"按报错信号查"的表来发现。** 它们的共同形态是：
**退出码 0、文件照样产出、格式完好，但内容是空的、或来自上一个病例。**

三个实例（均已在脚本中修复，此处记录形态与教训）：

| # | 位置 | 现象 | 根因 | 为什么难发现 |
|---|---|---|---|---|
| 1 | `00b` | on-target 比例输出为**空字符串**，WES/WGS 判不出来，退出码 0 | awk 取 `$5` 当 bases，但 mosdepth summary 列序是 `chrom length bases mean min max`，`$5` 是 **min**（恒为 0）；外层 `\|\| true` 吞掉错误，末尾 `rm -rf` 删掉中间产物 | 值为空还算显眼，是三者中最容易发现的 |
| 2 | `02b` | somalier relate 抛 `IOError: cannot open trio.ped`，脚本继续执行并打印「✅ QC 完成」。**亲缘门实际没跑却报告跑过了** | PED 由 `03` 末尾生成，而 02b 跑在 03 之前，新病例首跑时必然不存在；且 `${PED:+--ped "$PED"}` 判的是"变量非空"（路径字符串恒非空）而非"文件存在" | 日志里有对勾，不逐行看 stderr 就会以为过了 |
| 3 | `config.sh` | 命令行 `PANEL_FILE=xxx bash 05_...` 传入的值被 source 时静默覆盖，05 用了**上个病例的 CAKUT+先心 panel**，出 5 条候选（应为约 500 条） | `export PANEL_FILE="...固定路径"` 为**无条件赋值**，吞掉外部传参 | **最危险**。产出的是真实基因、带完整 CADD/REVEL 评分、格式无懈可击的表，且与该 panel **内部完全自洽**（候选全在 panel 内），任何交叉校验都不触发 |

> ⚠️ 同一根因后来在 `RESULTDIR/WORKDIR/LOGDIR` 上**再次出现**（2026-08-07，做负向测试时 `RESULTDIR=/tmp/xxx` 被静默忽略，测试"通过"了但测的是错的东西）。说明**只修具体实例是不够的，必须按类清除**。

### 通用防线（已固化为脚本，新病例必跑）

1. **`00a_preflight.sh`（开跑前）** —— 把"换病例时最容易残留上一例配置"的部分，在消耗任何算力之前显式打印并断言。
2. **`98_sanity_check.sh`（出报告前）** —— **量级断言**。这是发现静默失效最可靠的手段：不看它有没有报错，只看**每一步产物的数量级是否落在合理区间**。WES trio 的经验区间已内置（变异总数 2–12 万、全基因扫描候选 100–3000 条、hiConfDeNovo 1–300 等）。
3. **`PANEL_SCOPE` 声明**（config 第 6 节）—— `allgenes` / `panel`。**这是能确定性抓住"误用其他病例 panel"的唯一判据**：错误 panel 的产物内部自洽，没有对照物就无法判定；只有把"本例应扫什么范围"作为**意图**声明出来，脚本才有东西可比。00a 与 98 都会硬断言 `PANEL_SCOPE` 与 `PANEL_FILE` 实际基因数是否一致。

### 写脚本时的两条硬规矩（防止再造同类 bug）

- **⛔ 凡"换病例要改"或"调试时可能想临时指向别处"的变量，一律写成 `${VAR:-默认}`，绝不用裸赋值。** 参考库路径（`REFDIR` 等）跨病例共用，可裸赋值。已按此规则改造：`CASE_ID` `WORKDIR` `RESULTDIR` `LOGDIR` `SEQ_DATA_ROOT` `PANEL_FILE` `HPO_FILE` `PANEL_SCOPE` `PANEL_RATIONALE`。
- **⛔ 判"文件存在"用 `[ -f "$F" ]`，不要用 `${F:+...}`**（后者判的是变量非空，路径字符串永远非空）。凡关键步骤失败即 `exit 1`，不要用 `|| true` 吞错误后继续打印"完成"。

### 修改断言后必须做**负向测试**

新增/修改任何断言后，不能只验证"正常数据能通过"——**必须构造一次"当初那个错误"，确认断言真的会失败**。
实测教训：`98_sanity_check.sh` 第一版对错误 panel 场景只给了个 ⚠️ 警告就放行（因为产物内部自洽），是负向测试暴露了这一点，才引入 `PANEL_SCOPE`。**只跑正向测试会让人误以为防线已经建好。**

---

## 已踩坑排错表(按报错信号查)

| 报错信号 | 根因 | 修复 |
|---|---|---|
| `CMAKE_PREFIX_PATH: unbound variable` | conda 激活脚本与 `set -u` 冲突 | 激活用 `set +u; conda activate trio; set -u` 包裹(脚本已改) |
| `line NN: dbsnp: unbound variable` 之类 | **macOS 系统 bash 3.2 不支持关联数组 `declare -A`** | 改用普通数组(脚本已改)。这是 macOS 通病,写任何脚本都避开 declare -A |
| `samtools ... unrecognized command 'dict'` / 各种旧式报错 | **conda 把 samtools 装成了古董版 0.1.19**(被 VEP 相关 perl 包 `perl-bio-samtools` 硬依赖拖回) | `conda remove perl-bio-samtools ensembl-vep perl-bio-db-hts` 后 `conda install "samtools>=1.20"` → 1.22.x |
| `samtools dict` 不存在 | 旧 samtools 无该子命令 | 改用 `gatk CreateSequenceDictionary` |
| VEP 启动 `exit 139` 段错误 | **ensembl-vep 在 Apple Silicon(arm64) bioconda 版段错误** | **弃用 VEP,改 snpEff+SnpSift**(arm64 原生 Java,稳)。注释链见 04 脚本 |
| GATK HaplotypeCaller `RuntimeException: CRAM version 3.1 is not supported` | **samtools 1.22+ 默认写 CRAM 3.1,GATK 4.6 的 htsjdk 只认 3.0** | `samtools view -C --output-fmt-option version=3.0 ...`(02 脚本已加)。已生成的 CRAM 转码即可,不必重新比对 |
| 下 known-sites `curl (56) error 403` | 旧 GCS 桶 `genomics-public-data` 已失效 | 正确桶 `https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/`,用 `.gz`+`.tbi` |
| slivar gnomAD 库 404 | URL 错 | `https://slivar.s3.amazonaws.com/gnomad.hg38.genomes.v3.fix.zip`(~4GB) |
| snpEff `OutOfMemoryError: Java heap space` | 默认堆太小,加载 GRCh38.p14 库时 OOM | `export _JAVA_OPTIONS="-Xmx${MAXMEM_GB}g"`(04 脚本已加) |
| SnpSift extractFields `INFO field 'dbNSFP_xxx' not found in VCF header` | 请求了未注入的字段(dbNSFP 未就绪时) | 05 脚本已改为**动态探测**字段是否存在,缺失则不请求 |
| dbNSFP 下载反复 `curl (18)`/`(56)`/`(33)` 中断 | 50GB 学术版单连接服务器不稳、断点续传支持时好时坏 | `curl --http1.1 -C - --retry 100 --retry-all-errors --speed-time 60 --speed-limit 200`;多次重试;下完 `bgzip -t` 验完整性再用。dbNSFP 是可选增强,缺它 04 会降级为 snpEff+ClinVar |
| mosdepth 读 CRAM `ERROR: specify a reference file` | CRAM 解码需参考 | mosdepth 加 `-f "$REF_FASTA"`(02 脚本已加) |
| SpliceAI 注释后**一条都没注上(不报错)** | 注释源与 VCF **染色体命名不一致**(Ensembl 版 `14` vs 流水线 `chr14`) | 一次性 `bcftools annotate --rename-chrs` 给 SpliceAI VCF 加 chr 前缀再建索引(见「4 — SpliceAI 注释」)。这是静默失败,务必用 `tabix chr14:...` 能否查到来验证 |

---

## 若资产不在位(新机器 / 重建)

按 `00→01→01b` 顺序重建。关键约束:
- **先看「步骤 0:硬件门槛」**——新机器上第一件事是确认物理内存 ≥32GB,否则不必往下重建计算侧资产(判读侧不需要重建任何东西)。
- **参考库不必每台机器重建**:`REFDIR` 在共享外置盘上,新机器插上盘、跑一次 `00_setup_env.sh` 装 conda 环境(~2GB,唯一装在本机的东西)即可复用全部参考资产。
- **参考版本统一 GRCh38**,全链(基因组/known-sites/snpEff库/ClinVar/dbNSFP/slivar-gnomAD/**SpliceAI 预计算 VCF/somalier sites**)必须同一版本。基因组建议用带 decoy/ALT 处理的 analysis set(利于 PKD1 等旁系同源区 mapping quality),并在 manifest 里记明所用版本。
- conda 用 miniforge(arm64 原生);工具集见 00 脚本(含 somalier、SpliceAI/Pangolin 或预计算注释所需工具)。
- 存储:参考库 ~40GB + dbNSFP(ANNOVAR 88GB 解压)+ SpliceAI 预计算 VCF(SNV~28GB)+ 中间产物,建议外置盘(APFS 格式化,支持符号链接/POSIX 权限,exFAT 会出诡异错误)。做成多病例共享参考库,新病例只改 WORK/RESULT 指向。
- **SpliceAI 预计算 VCF 下载源**(01c 用):优先 **Ensembl FTP,免授权、可 curl** —— `https://ftp.ensembl.org/pub/data_files/homo_sapiens/GRCh38/variation_plugins/`,取 `spliceai_scores.{raw|masked}.snv.ensembl_mane_v1.4.grch38.vcf.gz`(+`.tbi`,~28GB)。**raw 敏感度高(剪接挖掘首选),masked 更少假阳**;MANE 范围对临床够用。下完必做 chr 前缀转换(见「4」)。**indel 版只在 Illumina BaseSpace(需 `bs` CLI 登录)**,占比小可暂缺,04 支持 SNV-only。
- **dbNSFP 实际走 ANNOVAR 格式(非 SnpSift)**:本项目用 **ANNOVAR + dbNSFP 4.7a**(`hg38_dbnsfp47a.txt`,ANNOVAR 装在 `$REFDIR/../tools/annovar/`)。04 第2步用 `table_annovar.pl -protocol dbnsfp47a -operation f -vcfinput`,字段为**裸列名**(REVEL_score/CADD_phred/AlphaMissense_pred/MetaRNN_pred/SIFT_pred/Polyphen2_HDIV_pred)。
  - ⚠️ ANNOVAR 需**解压后的 `.txt`(~88GB)+ `.idx`**(按索引 seek 明文,不能读 .gz);拿到官方 `.txt.gz`+`.idx.gz` 后 `gunzip` 成 `.txt`/`.idx`。ANNOVAR 学术版免费注册取(~267MB)。
  - ANNOVAR 的 dbnsfp47a **不含 gnomAD 频率列**——无妨,频率过滤由 05 的 slivar gnomAD gnotate 库承担。
  - ⚠️ **dbNSFP 近似必备**:缺它则无 REVEL/AlphaMissense/CADD → ACMG 的 **PP3/BP4 直接不可用**,判读强度下降;降级模式须在报告/manifest 显式声明,不可当无损降级。05 字段探测同时兼容 ANNOVAR 裸名与 SnpSift `dbNSFP_` 前缀,缺失自动跳过。
- **VerifyBamID2 资源自带**(conda 包内),MCC 开箱即用,无需单独下载。
- **SpliceAI 预计算 VCF 走 BaseSpace(需授权),尚未纳入自动下载**:01c 会自动下 somalier sites(小),SpliceAI 需手动取或设 `SPLICEAI_SNV_URL` 环境变量;未就绪时 04 自动跳过 SpliceAI 注释、剪接挖掘退化为对小范围现算。

---

## 临床级验证与运行溯源(部署前 + 每次运行)

- **GIAB trio 基准(部署/换机/改流程后一次;脚本 `07_benchmark_giab.sh`)**:公开真值三口之家 **HG002(子)/HG003(父)/HG004(母)**。⚠️ **arm64 无 hap.py 包,改用 RTG `rtg vcfeval`**(已装,Java 跨平台)对 HG002 与 GIAB v4.2.1 高置信区比对,报 **SNV/indel 灵敏度/精度**;de novo FDR 用 hiConfDeNovo 标记数相对 HG002 真 de novo(个位数)估计。reads 数十GB级,仅明确要做临床级验证时跑。CNV 另找真值(GIAB CNV / T2T)。
- **每次运行输出 run manifest**:记录所有工具版本、参考构建版本与校验和(md5/`bgzip -t`)、关键参数、样本→个体映射、QC 汇总(覆盖度/somalier/MCC)。便于复现与质量追溯。

### LLM 判读层的验证(pipeline 不需要、但本 skill 必须——因为编排层含模型推理)

生信 pipeline 错是确定性的(一次验证抓住、改完固定);但 skill 的判读层是**非确定性**的,同一病例跑两次可能给出不同候选排序/ACMG 定级,**单次跑通不构成正确性证据**。故 skill 改动后需额外做两件事:

- **阳性对照回归(改 skill 后必跑)**:维护 3–5 个**已知最终答案**的既往病例(至少覆盖:一个 confirmed de novo、一个反式复合杂合、一个亲代嵌合致复发、一个真阴性)。每次修改 SKILL.md 或 reference 后整套重跑,**必须全部命中原答案**;命中率下降即回退。这是判读层的 HG002。
- **n≥5 重复稳定性测试**:同一病例连续跑 5 次,比对候选排序与五道门的判定是否一致。**结论在多次运行间不稳定的环节,就是必须进一步代码化(移出模型推理)的环节**——把该环节的判断改写成脚本/断言,直到稳定。

---

## 关键实操提醒(阶段⑤会用到)

- **VCF 样本列顺序 = GATK 按样本名字母排序**,不一定是"父母子"。解读基因型前先 `bcftools view -h ... | tail -1` 核实列顺序,再对应到 PED。
- **性别/亲缘/指纹现由 2b 的 somalier 主导**;下面两条为无 somalier 时的手动兜底:
  - **胎儿/先证者性别判定(兜底)**:`samtools coverage -r chrX/chrY` 看平均深度,chrX≈常染色体基线且 chrY≈0 → 女(XX);chrX≈半 + chrY 有覆盖 → 男(XY)。回填 config.sh 的 SEX_ 和 PED。注意性染色体非整倍体(XXY/45,X/XYY)会打乱比值,产前可作为附带发现单列。
  - **既往报告身份核验(兜底)**:报告变异若为 GRCh37,用 `https://rest.variantvalidator.org/VariantValidator/variantvalidator/GRCh38/<NM>:<c.变异>/all` 按 cDNA 命名拿 GRCh38 坐标(比 liftOver chain 可靠),再 `bcftools view -r chr:pos` 去 VCF 核对基因型。
- **多等位位点(GT 含 2)** 的遗传模型判断不可全信工具,人工看原始 reads 复核(HLA 区尤其是比对伪影热点)。
- **线粒体(可选增益)**:多数外显子试剂盒的 off-target reads 对 mtDNA 有可观覆盖,必要时可用 mutserve/mity 从 WES off-target 调 mtDNA 变异(含异质性),不必一律判"WES 无法覆盖线粒体"。

---

## 变异伪影核实与「三类变异清单」的实操命令(阶段⑥出清单前必跑)

SKILL.md 的「三类变异清单」节规定了**必须过的伪影筛**;本节给出对应命令。核心原则:**caller 的 GT 与 AD 都不可信,凡要给某变异权重就回原始 BAM 复核**。

### 1. 回原始 BAM 取三人真实 AD(最常用,一条命令搞定全部候选)

```bash
# 位点清单: 两列 chrom<TAB>pos
bcftools mpileup -f "$REF_FASTA" -T sites.pos -a AD,DP -q 0 -Q 13 -d 3000 \
  fetus.bam father.bam mother.bam \
| bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t[%AD\t]\n' > raw_ad.tsv
```
- ⚠️ **`bcftools query` 是 bcftools 1.x 的格式化输出子命令**(旧文档里的 `bcftools view` 不做这个);`%ALT` 会带 `<*>` 占位等位,解析时注意末位不是真 alt。
- ⚠️ **indel 不能按 ALT 字符串精确匹配**:mpileup 与 GATK/Sentieon 对 indel 的表示与左对齐方式不同,精确匹配会**静默返回 0 条 alt**,被误读成"原始读段不支持"。**indel 一律改用"该位点任意 alt 等位之和"**(AD 除首位 ref 与末位 `<*>` 外全部相加)作为判据,SNV 才用精确匹配。(2026-07-30 实测踩到:先按精确匹配得出"20 个候选只有 1 个成立",改用任意 alt 后 7 个由"不支持"变为"边缘/遗传"。)

判据:
- 亲代任意 alt **VAF ≥15%** → 实为遗传,不是 de novo。
- 亲代 alt reads ≥3 且 VAF ≥3% → **嵌合门不通过,禁止赋 PS2**(但先看是否成簇于 segdup,多数是比对伪影而非真嵌合)。
- 先证者 VAF **<25%** 而深度充足 → 噪音或低比例嵌合,不能按杂合处理。
- 三人 VAF 都在 8–20% → 伪影(真杂合应≈50%)。

### 2. 看某位点逐读段的 MAPQ / NM(判断是否比对伪影)

```bash
samtools mpileup -f "$REF_FASTA" -r chr16:88712887-88712887 -q 0 -Q 0 -d 2000 \
  --output-extra MAPQ,NM fetus.bam
```
- ⚠️ **`--output-extra` 的列顺序由 samtools 固定(QNAME,FLAG,RG,MAPQ,然后才是自定义 tag),不按你写的顺序**。加了 QNAME 就会整体右移一列,直接按下标取会把 QNAME 当 MAPQ 解析出一堆 0。取列前先用两列的最简形式核对一次。
- MAPQ 普遍 60 且 NM≈0 → 该区**比对干净**,不要再推测"旁系同源吸引读段";此时"长串三人皆 1/1"的成因通常是**参考序列携带少数单倍型**(查 popmax 即可确认),或**邻近常见 indel 引发局部重组装伪变异**。

### 3. 查是否落在均聚物 / 短串联重复(stutter 判定)

```bash
samtools faidx "$REF_FASTA" chr1:103533835-103533860   # 取位点上下游 ~±12bp
```
父母"各携带一个不同移码"且**位于同一位点**时必做此步。若上下文是 polyA/polyT 等均聚物,且原始 AD 显示多种长度等位各占 10–15%,即判 PCR stutter,不得作为夫妇共同携带的隐性致病变异。

### 4. 参考少数等位 / 频率矛盾的快速判定

```bash
bcftools query -r <区间> -f '%POS %REF>%ALT [%GT ] popmax=%INFO/gnomad_popmax_af CLNSIG=%INFO/CLNSIG\n' ann.freq.vcf.gz
```
- 成片位点 `1/1 1/1 1/1` 且 popmax > 0.5 → 参考基因组少数等位,非变异。
- ClinVar 标 Pathogenic 但 popmax 达 BA1 级(如 >5%)→ 以频率为准,并在清单中写明这一矛盾。

### 5. 3-C(夫妇共同携带)专用扫描 —— 不看先证者基因型

主流程所有筛选都隐含"先证者携带"前提,**3-C 必须单独跑**:遍历注释后 VCF,条件为 `popmax ≤0.05` + 亲代 GQ≥30/DP≥20 + (HIGH impact ∥ ClinVar-P/LP ∥ SpliceAI≥0.5),按基因聚合后分两形态输出:**(a) 双方携带同一变异**、**(b) 同基因内各携带不同变异**,并标注先证者是否遗传到。命中结果几乎全部需要过上面 1–4 的伪影筛。

### 6. 覆盖盲区清单(供「未覆盖清单」与"第二打击可能藏在哪"两用)

```bash
snpEff genes2bed -dataDir "$SNPEFF_DATA" GRCh38.p14 -f panel.txt > panel_genes.bed
bedtools intersect -a <(zcat < mosdepth/fetus.thresholds.bed.gz | tail -n +2) \
                   -b panel_genes.bed -wa -wb > panel_cov.tsv
# 再按基因聚合 ≥20× 碱基占比,列出 <95% 的基因
```
mosdepth 用 `--by <CDS.bed> --thresholds 1,10,20,30,50,100` 产出 `thresholds.bed.gz`(每区间各阈值达标碱基数)。

### 7. 环境预检(否则整条注释链静默产出 0 注释)

```bash
java -version || { echo "无 JDK: snpEff/SnpSift 会静默退出且注释 0 条"; exit 1; }
```
根因(2026-07-30 实测):**本机所有位置都可能没有 JDK**——trio 环境的 openjdk 会被后续装包解掉,`/usr/libexec/java_home` 同样找不到。而 snpEff/SnpSift 的 bioconda 包只是 python wrapper,**无 Java 时它们把错误打到 stderr 后正常退出**,脚本退出码 0、VCF 照样产出,但 `ANN=`/`CLNSIG=`/`SpliceAI=` 全为 0 条。

修复:**另建独立环境**,不要往 `trio` 里装(该环境有过 `perl-bio-samtools` 把 samtools 连带降级成 0.1.19 的事故史):
```bash
conda create -y -n java "openjdk>=17"
# ⚠️ conda 的 openjdk 包不创建 $PREFIX/bin/java 符号链接,真实路径在 lib/jvm/bin
export PATH="$HOME/miniforge3/envs/java/lib/jvm/bin:$HOME/miniforge3/envs/trio/bin:$PATH"
```
注释后务必断言 `grep -c 'ANN='` 与 `grep -c 'CLNSIG='` 非 0(SpliceAI/dbNSFP 为可选增强,为 0 时给 WARN 并在 manifest 标注降级)。

另需澄清一处易误判:**ClinVar VCF 不带 chr 前缀(contig ID=1)而流水线 VCF 带 chr,但 SnpSift annotate 能正确匹配**(已在既有结果上实测:36,298 条中 11,782 条有 CLNSIG)。**只有 SpliceAI 那条链需要 `--rename-chrs`,ClinVar 不需要**——不要去"修"一个不存在的 bug。

---

## 2026-08-22 王悦家系新增的三个坑（性能 + 静默失效新变种 + 注释陷阱）

### 1. ⚡ HaplotypeCaller 用 `-Xmx8g` 比 `-Xmx25g` 快一倍（config 的自适应堆对这一步是反效果）

实测（同一台 M1 Max/64GB、同一批 WES 数据）：

| 样本 | Java 堆 | 速度 | 总耗时 |
|---|---|---|---|
| P3_FA | `-Xmx25g`（config 按物理内存 40% 自动给出） | 1,596 regions/min | **133 分钟** |
| P2_WY / P1_WXH | `-Xmx8g`（手动指定） | 3,202 regions/min | **52 / 82 分钟** |

根因：堆过大导致 G1GC 停顿变长、缓存局部性变差。**HaplotypeCaller 不吃大堆**（实测 RSS 仅约 1.2GB）。
→ 建议 03 脚本对 HaplotypeCaller 单独用 `-Xmx8g`，`MAXMEM_GB` 仅用于 CombineGVCFs/GenotypeGVCFs/snpEff。

**另外：arm64 上 GATK 的 Intel GKL 原生库（libgkl_*.dylib 仅 x86_64）加载失败，PairHMM 退化为纯 Java 且单线程。**
→ 三样本 HaplotypeCaller **必须并行跑**（每个约占 1 核），串行会白白浪费 8/10 核。8.4 小时 → 约 3 小时。

### 2. ⛔ 静默失效新变种：判据被观测行为污染（`pgrep -f` 自匹配）

写了个等待脚本，判据是 `running=$(pgrep -f HaplotypeCaller | wc -l)`，为 0 才继续。
结果**永久卡在等待态**——因为每次人工查进度敲的 `ps aux | grep HaplotypeCaller`，其命令行本身含该关键词，被 pgrep 计入。
形态：不报错、不退出、日志停在最后一行，**与"正在正常运行"完全无法区分**；而且**查得越勤越容易卡住**。

⛔ **规则：判「进程是否结束」绝不用会匹配到自己的字符串模式。** 改用不受观测影响的产物状态判据：
文件存在 + 记录数断言 + 临时目录是否已清空。

配套做法（已验证）：**HaplotypeCaller 先写入 `$OUTDIR/tmp_hc/`，通过记录数断言（>10万条）后再 `mv` 入正式路径**。
这样"半成品 GVCF 被下游当成品"这一类风险被彻底消除，等待判据也变成确定性的。

### 3. ⚠️ 注释陷阱：snpEff 把 MNV/双碱基倒位拆成两个 SNV，造出假的无义变异

实例：OTUD7A chr15:31484354 T>G 与 31484355 C>A，**相位均 `0|1`、AD 完全相同（6,7）**，实为同一密码子内的双碱基倒位。
snpEff 分别注释为 `p.Glu581Ala`（MODERATE）与 **`p.Glu581*`（HIGH impact, CADD 40）**。
VariantValidator 联合判读 `g.31484354_31484355delinsGA` → `NM_001382637.1:c.1741_1742inv` → **`p.(Glu581Ser)`，错义**。

→ 该假"无义变异"是全基因扫描里 CADD 最高的条目，若不核实会直接进候选清单顶端。
⛔ **凡相邻位点（间距 ≤2bp）且相位相同、AD 相同者，必须按 MNV 送 VariantValidator 联合判读**，不得采信 snpEff 的逐 SNV 注释。

### 4. 补充：`bcftools mpileup -T` 的位点文件必须按参考 .fai 顺序排序

位点文件染色体顺序错乱（如末尾又出现 chr7）时，**mpileup 静默返回 0 行**，不报错。
排序方法：`awk 'NR==FNR{o[$1]=FNR;next}{print o[$1]"\t"$0}' $REF.fai sites.pos | sort -k1,1n -k3,3n | cut -f2,3`

---

## 四人家系（quad）分析流程 —— 2026-08-24 葛晴家系新增

**适用场景**：**复发病例** —— 同一对父母有两次异常妊娠 / 两个患儿，且两份子代数据都拿得到。
此时最有判别力的证据是「**两个子代共有、而父母不共有**」的变异，**三样本流程做不出来**。

### 意图声明：`FAMILY_MODE`（与 `PANEL_SCOPE` 同一设计动机）

`config.sh` 新增 `export FAMILY_MODE="${FAMILY_MODE:-trio}"`，当前取值 `trio` / `quad` / `singleton`；三种模式都走 `98` 与 `99`，Singleton 的专门收口语义见本手册开头。
**动机与 PANEL_SCOPE 完全一致**：「配了四个人却跑了三人流程」产出的是一份内部完全自洽、
格式无懈可击的 trio 结果，任何交叉校验都不触发——只有把「本例是几口人」作为**意图**声明出来，
脚本才有东西可比。`00a` 与 `98` 都会硬断言。

quad 模式下 config 还需填：`ID_FETUS1` / `FQ_FETUS1_R1` / `FQ_FETUS1_R2` / `SEX_FETUS1`。
`config.sh` 提供 `all_sample_ids()` 供各脚本统一遍历。
⚠️ **样本命名仍须保证字母序 = 先证者 < 母 < 父 < 第二子代**（如 P1_/P2_/P3_/P4_），
因为 05 脚本硬编码 `GEN[0]=先证者 GEN[1]=母 GEN[2]=父`；P4 排在最后不会打乱这个顺序。

### 运行顺序（与 trio 的差异处）

| 步骤 | trio | quad |
|---|---|---|
| 00a preflight | 6 个 fastq | **8 个 fastq** + FAMILY_MODE 一致性断言 |
| 02 比对 | `father` `mother` `fetus` | 再加 **`fetus1`**（trio 模式下跑它会被拒绝，已做负向测试） |
| 02b QC | `02b_qc_somalier.sh`（3 样本） | **`02bq_qc_quad.sh`**（4 样本；MCC 对**两个子代各做一次**） |
| 02c 亲缘仲裁 | 按需 | **`02c_king_kinship.sh`**（见下节） |
| 03 call | `03_call_trio.sh` | **`03q_call_quad.sh`** —— HC×4 并行(-Xmx8g，先写 `tmp_hc/` 过记录数断言再 mv)，<br>产出 `quad.filtered.vcf.gz`(4样本) **并由它抽样本得到** `trio.filtered.vcf.gz`(3样本)，<br>后者继续喂既有 03b/04/05 链，**注释只跑一遍**，无额外 ANNOVAR 开销 |
| 03b/04/05 | 不变 | 不变（跑在抽出的 trio VCF 上） |
| **05q 四人专项** | — | **`05q_quad_shared.sh`** —— 一条命令跑完三件事，见下 |
| 98 断言 | 3 样本 | 4 样本 + quad 产物断言 + 交集候选量级断言 |

### `05q_quad_shared.sh` —— 四人专项分析入口

跑在 05 之后，从 config 自动取参，依次执行三个脚本：

1. **`quad_shared_models.py`** —— 六种交集模型：①X连锁隐性共有 ②**共有 de novo（提示亲代生殖腺嵌合）**
   ③AR纯合共有 ④母源杂合共有（显性外显不全）⑤父源杂合共有 ⑥反式复合杂合共有
2. **`pheno_reverse_search.py`** —— 表型优先反向搜索（表型 panel 内放宽至不限后果类型）
   + 全基因组 ClinVar P/LP 扫描 + 全基因组 HIGH impact 扫描
3. **`carrier_scan_3C.py`** —— 3-C 夫妇共同携带（**不看子代基因型**的独立扫描，
   主流程一切筛选都隐含"先证者携带"前提，故 3-C 必须单独跑）

入口脚本开跑前**硬断言 quad VCF 的样本列顺序**与 config 的字母序一致——列错位会让基因型被整体错读，
且不报错。**三个脚本的输出都只是「待核实清单」**，写进报告前必须逐条回原始 BAM 过伪影筛。

### 实测经验值（葛晴家系，WES 四人）

- 比对：每样本约 3.5 小时（2 个并行、THREADS=5、MAXMEM_GB=12），四样本分两批约 7 小时
- HaplotypeCaller：四样本并行、-Xmx8g，约 3 小时（最慢样本决定）
- 四人联合 call 后 PASS 变异 **35,880** 条；四人交集六模型合计 **159** 条
- **交集模型的伪影率极高**：本例②"共有 de novo"仅 1 条、经原始读段复核为伪影（四人 alt 0–1 条）；
  ⑥复合杂合 5 条全在 HLA-DRB1 / 嗅觉受体伪影区。**"共有"本身不是证据，只是缩小范围的手段。**

---

## 2026-08-24 葛晴家系新增的坑

### 1. ⛔ 旁系重复拷贝与母基因的 cDNA 编号会完全撞车（本次最重要的发现）

外院报「**NOTCH2** NM_024408.4 c.74-1G>A，LP，Alagille 综合征」。复核：真 NOTCH2 位点
（chr1:120,029,988）四人覆盖 309–375×、**<20× 的碱基数为 0**，alt 读段仅 0–3 条 → 该变异不存在。
但全基因组 HIGH-impact 扫描找到真身：**NOTCH2NLR chr1:120,763,627 c.74-1G>A**，
母亲杂合 VAF 54%、两胎均携带 —— **cDNA 命名一字不差，基因却是 733 kb 外的旁系拷贝。**

**根因**：NOTCH2NL 家族（NOTCH2NLA/B/C/R）是 1q21.1 上 NOTCH2 前几个外显子的人类特异性重复拷贝。
实测：真 NOTCH2 该段正链 `CACTGCAATGCTAAAAATAAA` 的**反向互补**与 NOTCH2NLR 该段正链
**逐碱基完全相同**。序列同源 → 外显子结构与 cDNA 编号自然对齐 → `c.74-1` 在两个基因里指向同源位点。
注释流程一旦把变异归错拷贝，就产出一个基因名错误、但命名格式完全合法的"致病变异"。

**同类高风险区**：SMN1/SMN2、PKD1 及其假基因、CYP21A2/CYP21A1P、GBA/GBAP1、STRC/STRCP1、
OTOA、HBA1/HBA2、IKBKG/IKBKGP1、NEB 三联重复。

**固定动作（复核任何外院报告变异时）**：
1. **先按坐标验位点，不按基因名验**：VariantValidator 解析 cDNA → GRCh38 坐标 → `bcftools query -r`。
   查不到时**绝不直接判"外院假阳性"**，先做 2–4 步。
2. 回原始 BAM 看该位点**有无覆盖空洞**（`samtools depth -a` 数 <20× 的碱基），排除"没测到"。
3. **拿 `c.XXX` 去全变异表里搜同名 cDNA**，看是否落在旁系基因上。
4. 候选到手后必查三项：**MAPQ 分布**（旁系区大量 MAPQ 0–40；本例母亲 305 条中仅 62 条 MAPQ 60，
   含 18 条 MAPQ 0）、**孟德尔一致性**（本例胎儿判 1/1 而父亲零 alt = 常染色体不可能）、
   **ClinGen gene-disease validity**（NOTCH2NL 全家族无记录）。
5. 措辞要分清：**"变异真实存在"与"基因归属正确"是两件事**。本例结论是"Alagille 诊断不成立"，
   而非"外院测错了"。

### 2. ⚠️ somalier 的 relatedness 会整体偏移，用 KING-robust 仲裁（已固化）

本例 somalier 给出：四对亲子 **0.721–0.782**（应 0.5）、全同胞 0.801、**无血缘的父母对 0.587**
（ibs0 仅 30/9,641）。`98` 据此判亲缘门未通过。

**识别要点**：偏移是**系统性**的——所有配对同向抬高约 +0.25（含亲子对）；而**真近亲只抬高父母对、
亲子对基本不动**。这个形态本身就能区分"估计量问题"与"生物学信号"。

**仲裁手段**：`02c_king_kinship.sh` + `king_kinship.py`，用 **KING-robust** 从真实 VCF 重算
`φ = [N(Aa,Aa) − 2·N(AA,aa)] / [N(Aa_i) + N(Aa_j)]`，**不依赖任何等位基因频率面板、对群体结构稳健**。
本例仲裁结果：亲子 0.259–0.265、同胞 0.270、**父母 0.0138（无血缘）**，n=32,611 位点。
判定阈值（KING 标准）：一级 >0.177、二级 >0.0884、三级(一级表亲) >0.0442、四级 >0.0221；
**亲子 vs 全同胞靠 IBS0 区分**（亲子 ≈0，本例 ≤0.0007；同胞 0.0141）。
**交叉验证**：近亲子代应杂合度**下降**；本例两胎杂合/纯合比（1.503、1.482）**高于**父母（1.447、1.460），
方向相反 → 排除近亲。

**98 已改为两段式**：somalier 不过 → 自动查 KING 结果 → KING 通过则降为 **WARN 并强制要求报告写明
仲裁全过程**；KING 也不过、或**压根没跑 KING → 维持 FAIL**。⛔ 任何情况下都不允许手动放行。
（已做三项负向测试：删 KING 文件→FAIL、篡改 KING 结果→FAIL、缺 quad 产物→FAIL。）

### 3. ⚠️ 三个"查询返回 0 行却不报错"的新实例

- **`bcftools query -f` 里写了 VCF 中不存在的 INFO 字段 → 整个查询返回 0 行**。
  本例请求 `%INFO/gnomad_popmax_af` 查 `trio.annot.vcf.gz`，但该字段是 slivar 在 `models.vcf`
  阶段才注入的，注释 VCF 里没有 → 0 行。**取数前先 `bcftools view -h | grep '^##INFO'` 核对字段名。**
- **`bcftools view -i 'INFO/X!="."'` 对 String 类型字段静默失效**。本例 `hiConfDeNovo` 实有 21 条，
  该过滤返回 0 条。改用 `grep 'hiConfDeNovo'` 后正确。**String INFO 字段一律用 grep 解析，不用 -i 表达式。**
- **`snpEff genes2bed` 输出【不带 chr 前缀】**，与流水线 VCF/BED 的 `chr1` 对不上，
  `bedtools intersect` 返回 0 行只给一句 WARNING。**用前先 `awk '{print "chr"$1,...}'` 转换。**

### 4. ⚠️ GATK 在剪接位点造出的大片段插入几乎全是伪影

本例 21 条 hiConfDeNovo 经原始读段复核**存活 0 条**；其中 PRKRA、SKA3×2、SLC35A5、TDG 均为
「splice_acceptor/donor + 40 bp 左右的插入」，**四人原始 alt 读段全为 0**，且 MAPQ 全 60（比对干净）
—— 纯粹是 HaplotypeCaller 局部重组装的产物。
**判据**：凡 HIGH impact 且 ALT 长度 >20 bp、又落在剪接位点者，一律先回原始 BAM 复核再谈。
