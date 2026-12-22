# 生信流水线运行手册（阶段③④，Antigravity 本机版）

> 流水线脚本位于：`~/Projects/trio-wes-genome-data-analysis-skill/pipeline/scripts/`
> 配置模板：`config.example.sh` → 复制为 `config.sh`（含病例路径，已被 `.gitignore` 忽略，**绝不入库**）。
> 本机运行默认：`export SSD_ROOT=/Volumes/T9/genomics`。

---

## 一、本机已验证环境与资产清单（2026-12-22 巡检基准）

- **主机**：Apple M1 Max / 10 核 / 64GB RAM（满足 ≥32GB 比对与联合 call 硬门槛）
- **Conda 环境**（`$CONDA_ROOT=~/miniforge3`）：
  - `trio`：bwa-mem2 2.2.1、samtools 1.23.1、bcftools 1.24、tabix、gatk4、fastp 1.3.6、multiqc 1.35、snpEff/SnpSift、mosdepth 0.3.14、slivar 0.3.4、bedtools 2.31.1、somalier 0.3.2、verifybamid2、rtg、seqkit、python 3.10.20、perl 5.32.1
  - `java`：OpenJDK 25.0.2（`~/miniforge3/envs/java/lib/jvm/bin/java`，`config.sh` 已通过 `JAVA_ENV_BIN` 挂载，解决 `trio` 环境不含 `java` 导致 `fastqc`/`gatk`/`snpEff` 找不到 JVM 的问题）
  - `genome-sv-v2`：`delly 2.6.0` + `bcftools 1.24`（SV/CNV 补充环境，见 `cnv-sv-and-alphagenome.md`）
- **T9 参考库**（`/Volumes/T9/genomics/refs/`）：
  - `GRCh38/`：参考基因组 + bwa-mem2 完整索引 + known-sites（dbsnp138 / Mills / 1000G）+ `exons_cds.bed` + `gnomad.hg38.genomes.v3.fix.zip` + `somalier.sites.GRCh38.vcf.gz` + `spliceai_scores.masked.snv.hg38.vcf.gz`（注：目前仅有 SNV 预计算库，缺 Indel 库，遇到边界 Indel 剪接用 AlphaGenome 补评）
  - `annot/`：`clinvar_GRCh38.vcf.gz`、`snpeff_data/GRCh38.p14`、`dbNSFP/5.4a/dbNSFP5.4a_grch38.gz`（供 `gene-variant-pathogenicity` 精评）
  - `dbsnfp/`：`hg38_dbnsfp47a.txt` + `.idx`（供 `04_annotate.sh` ANNOVAR 批量注释）
  - `tools/annovar/table_annovar.pl`：已就位
- **磁盘空间红线**：
  - 本机内置 SSD 余量仅 ~28GB，**严禁将工作目录指向 `~/genomics`**，每次执行前必须确保 `export SSD_ROOT=/Volumes/T9/genomics`。
  - T9 剩余约 201GB：足够 1–2 例 WES trio（峰值 60–90GB）；若跑 WGS（单 trio 峰值 250–350GB），开跑前先检查 `df -h /Volumes/T9` 并清理历史 `work/` 临时文件或归档冗余压缩包。

---

## 二、全模式运行顺序（Trio / Quad / Singleton / mtDNA）

> **一次性建库脚本**（`00_setup_env.sh`、`01_download_refs.sh`、`01b_download_snpeff.sh`、`01c_download_spliceai.sh`）在本机与 T9 上**已完成**，换病例时**不要重跑**。

### 通用前置（所有病例必跑）

```bash
cd ~/Projects/trio-wes-genome-data-analysis-skill/pipeline/scripts
export SSD_ROOT=/Volumes/T9/genomics
cp config.example.sh config.sh   # 修改 CASE_ID、FAMILY_MODE、样本 ID/路径、SEX_*、PANEL_SCOPE/FILE/RATIONALE、HPO_FILE
bash 00a_preflight.sh            # ★ 必须第一个跑：拦截上一例残留配置与静默失效
bash 00b_detect_datatype.sh      # 抽样判定 WES / WGS → 回填 ASSAY 与 CAPTURE_BED
```

### 模式 A：`FAMILY_MODE=trio`（经典三人家系：父 + 母 + 先证者）

| 顺序 | 脚本 | 作用 | 运行建议 |
|---|---|---|---|
| 1 | `02_align.sh father` / `mother` / `fetus` | fastp → bwa-mem2 → 去重 → BQSR → CRAM 3.0 + mosdepth | 长耗时，后台异步跑；64GB 机器最多并行 2 样本，3 样本并行会因索引×3 吃满内存 |
| 2 | `02b_qc_somalier.sh` | somalier 亲缘/性别/指纹 + VerifyBamID2 母源污染(MCC) | 必跑；若亲缘值偏移加跑 `02c_king_kinship.sh` |
| 3 | `03_call_trio.sh` | HaplotypeCaller×3 → 联合定型 → 硬过滤 → `trio.ped` | 长耗时，后台异步跑 |
| 4 | `03b_denovo_refine.sh` | GATK 家系后验精修 → `hiConfDeNovo` / `loConfDeNovo` | 必跑，压假阳性 de novo |
| 5 | `04_annotate.sh` | snpEff + ANNOVAR(dbNSFP 4.7a) + ClinVar + SpliceAI | 中耗时，后台跑 |
| 6 | `05a_make_allgenes_panel.sh` | 生成全外显子兜底清单（如未更新） | 快 |
| 7 | `05_inheritance_filter.sh` | AD/de novo · AR 纯合 · AR 复合杂合 · XL 筛选与分层 | 快 |
| 8 | `98_sanity_check.sh` | **出报告前必跑**：产物量级断言 | 快 |
| 9 | `99_manifest.sh` | 生成 `manifest.json` 溯源清单 | 快 |

### 模式 B：`FAMILY_MODE=quad`（复发四人家系：父 + 母 + 两胎/两患儿）

- `02_align.sh` 依次跑 4 个样本：`father`、`mother`、`fetus`（先证者/当前胎）、`fetus1`（同胞/既往胎）
- QC 改跑 **`02bq_qc_quad.sh`**（两胎均做 MCC 与亲缘门控；亲缘异常时用 `02c_king_kinship.sh` 仲裁）
- 变异检出改跑 **`03q_call_quad.sh`**（产出 `quad.filtered.vcf.gz` 供四人家系交集 + 抽取 `trio.filtered.vcf.gz` 兼容后续步骤）
- 接着跑 `03b_denovo_refine.sh` → `04_annotate.sh` → `05_inheritance_filter.sh` → **`05q_quad_shared.sh`**（核心：两胎共有而父母不共有的交集模型）
- 疑难补充：`pheno_reverse_search.py`（四人表型反向搜索）、`carrier_scan_3C.py`（独立于子代基因型的夫妇共同携带扫描）
- 收口：`98_sanity_check.sh` → `99_manifest.sh`

### 模式 C：`FAMILY_MODE=singleton`（单先证者，无父母数据）

- 配置约束：`ID_MOTHER=""`、`ID_FATHER=""`；`VCF_PREFIX` 自动切换为 `proband`
- 流程：`02_align.sh fetus` → **`s03_call_single.sh`** → `04_annotate.sh` → **`s05_singleton_filter.sh`** → `98_sanity_check.sh` → `99_manifest.sh`
- **临床约束**：无父母样本时，严禁赋 `PS2/PM6`；同基因 ≥2 个杂合仅标“疑似复合杂合（未定相）”；无亲缘与 MCC 对照——以上必须在最终报告显式声明。

### 可选分支：线粒体专项文库（`smt_call_mito.sh`）

- 仅当测序机构单独交付 mtDNA 富集文库时，在 `config.sh` 填 `FQ_MITO_R1/R2` 后运行 `bash smt_call_mito.sh`（全基因组比对压 NUMT + Mutect2 线粒体模式）。
- 报告须注明已知限度：未做 shifted-reference 两遍法（控制区 16024–576 断点灵敏度下降）、<1–2% 低异质性需防 NUMT 残留、不覆盖大片段 mtDNA 缺失。

### 报告导出 PDF（`report2pdf.py`）

```bash
python3 report2pdf.py /path/to/report.md -o /path/to/report.pdf --password <8位密码>
```

---

## 三、已踩坑排错表（按报错信号速查）

| 报错信号 | 根因 | 修复 |
|---|---|---|
| `Unable to locate a Java Runtime`（fastqc/gatk/snpEff） | `trio` 环境未装 `java`，JDK 在独立 `envs/java` | 确保 `PATH="$HOME/miniforge3/envs/java/lib/jvm/bin:$PATH"`（`config.sh` 的 `JAVA_ENV_BIN`） |
| `CMAKE_PREFIX_PATH: unbound variable` | conda 激活脚本与 `set -u` 冲突 | 用 `set +u; conda activate trio; set -u`（脚本已内置） |
| `declare -A` 报错 / `unbound variable` | macOS 默认 bash 3.2 不支持关联数组 | 所有脚本禁写 `declare -A` |
| `samtools` 退化到 `0.1.19` 或 VEP `exit 139` 段错误 | `ensembl-vep`/`perl-bio-samtools` 在 arm64 段错误并拖低 samtools | **永久弃用 VEP**，保持 `samtools>=1.20` + snpEff/ANNOVAR/SpliceAI |
| GATK 报 `CRAM version 3.1 is not supported` | samtools 1.22+ 默认写 CRAM 3.1，GATK 4.6 只认 3.0 | 必须带 `--output-fmt-option version=3.0`（`02_align.sh` 已内置） |
| somalier 亲缘系数异常偏高触发 98 误报 | somalier 依赖等位频率面板，部分人群有系统偏移 | 跑 `02c_king_kinship.sh` 用 KING-robust 做独立仲裁 |
| `snpEff` `OutOfMemoryError: Java heap space` | 加载 GRCh38.p14 堆内存不足 | 保持 `export _JAVA_OPTIONS="-Xmx${MAXMEM_GB}g"`（64GB 本机默认 25GB） |
| `mosdepth` 读 CRAM 报 `specify a reference file` | CRAM 解码需参考基因组 | 加 `-f "$REF_FASTA"`（`02_align.sh` 已内置） |
| `PANEL_FILE` 跑出上一例的基因 | 命令行传参被旧版裸赋值覆盖 | 所有换病例变量均已改为 `${VAR:-默认}`，且 `00a`/`98` 会做 `PANEL_SCOPE` 硬断言 |

---

## 四、实操核查备忘

- **VCF 样本列顺序**：GATK 按样本 ID 字母序排列，解读前先跑 `bcftools view -h <vcf> | tail -1` 核实列顺序。
- **性别判定**：`samtools coverage -r chrX` / `chrY`（或看 `02b` somalier 输出）确认 XX/XY 后回填 `SEX_FETUS`。
- **既往 GRCh37 报告核验**：通过 VariantValidator（`https://rest.variantvalidator.org/VariantValidator/variantvalidator/GRCh38/<NM>:<c.变异>/all`）按 cDNA 解析 GRCh38 坐标，再 `bcftools view -r chr:pos` 核对本流程 VCF。
