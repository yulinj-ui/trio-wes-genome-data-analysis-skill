# 运行与输入契约

## 当前实现

- Python 3.10+ 标准库编排器；以参数数组调用工具，无 shell/eval；串行执行依赖图。
- `plan` 只检查文件、资源索引与依赖，并对 gCNV 执行 import 检查；不计算病例。
- `run` 按计划执行，失败保留暂存日志。目录锁防止同时运行；只有确认原进程已结束才可人工移除残留 `.running`。失败重跑保留失败日志；配置/代码变化使用新的运行目录。
- FASTQ：fastp → bwa-mem2/samtools sort → GATK MarkDuplicates → BQSR → BAM。输入 BAM/CRAM 假定已完成适用的重复标记/BQSR；程序核对样本名、排序、索引和 contig，不能据此证明前处理正确。
- Calling：GRCh38 主染色体按 XX/XY 切分二倍体/单倍体区间；排除 mtDNA、非主 contig、Y PAR；WES 必须提供捕获 BED。HaplotypeCaller → MergeVcfs → CombineGVCFs → GenotypeGVCFs。
- SNP/Indel 分型软过滤保留在 GF_FILTER，不销毁原始记录。阈值是研究默认值，需按 assay/试剂盒验证。低质量候选保留为 review。
- 规范化保留多等位基因型；snpEff 保留全部转录本，不使用 -canon。ClinVar、SpliceAI 为可选注释。dbNSFP5.3.1a 坏副本不接入；资源清单含 dbnsfp54 时自动运行完整 5.4a 批量注释，再提取候选。现有 ANNOVAR4.7a 可在上游注释后提供 VCF，本版没有直接复制旧 ANNOVAR wrapper。
- 候选：稀有/未知频率 + HIGH/MODERATE、SpliceAI 候选、ClinVar 候选或 phenotype_genes 命中。无注释计入 unannotated_alleles；若明确需要保留无注释条目，设置 allow_unannotated_review=true。表型基因扩大搜索仍受 max_af 配置影响，救援分析应另设有依据的过滤策略。
- WES gCNV：当前实现 CASE 模式，支持单个模型分片。模型训练需使用对应版本官方 cohort workflow；本包未实现可直接生产使用的 cohort 训练与多分片调度。
- WGS：DELLY 每样本发现 → 合并位点 → 各样本再定型 → 合并家系 VCF；SV 与 CNV 分别保留。暂不对小家系套人群 HWE 过滤。性染色体 SV 的二倍体模型局限保留，复杂倍性需要专项验证。
- ROH：从规范化全量 VCF 的 PASS、双等位、常染色体 SNP 取标记，低 DP/GQ 基因型掩蔽，外部 AF + 遗传图谱运行 bcftools roh。全流程没有把 ROH 判成 UPD。

## 最小配置

见 `examples/synthetic.case.json`，可直接运行小型无临床意义的测试。

必需：schema_version=1、case_id、build=GRCh38、assay=WES/WGS、family_mode、samples、probands、reference、output。路径相对于配置文件解析。

samples 每行包括 id、sex=XX/XY/unknown、father/mother（本次有测序数据者的 sample_id 或 null）；原始入口另填 r1/r2 或 bam。调用模块需要明确倍性，unknown 不自动猜测。

- family_mode：singleton/duo/trio/quad/pedigree，规模与模式一致；一般家系通过 parent IDs 表达。
- VCF 入口用顶层 vcf；其样本集合必须与 samples 完全一致。
- FASTQ 使用 known_sites 列表；WES 使用 capture_bed；gene_bed 是可选 GRCh38 0-based 半开区间四列 chrom/start/end/gene，用于 CNV 区域基因关联。
- tools：工具名到绝对执行路径。environment.PATH 应含正确 Python、Java 和生信环境；不能从另一个环境意外解析工具。
- frequency：field、number=A/1、status、database、version。来源不可用时 status=unavailable，不将信息缺失伪装为可靠未收录。
- resources：资源清单路径；examples/resources.local.json 是本次机器快照。只禁用坏库，不改写 T9 原文件。
- annotation：snpeff/gnomad_r3/clinvar/spliceai/dbnsfp 布尔开关。资源清单含 dbnsfp54 时默认启用 dbnsfp；显式 false 可关闭。snpeff_heap 默认为 8g，适配本机启动器的 JVM 参数。未显式指定 frequency 时优先用本次 dbNSFP 的 gnomAD4.1 joint AF；已有明确 frequency.field 配置保留，frequency.source=dbnsfp 可显式切换。gnomad_r3 仅在没有指定频率且未接入 dbNSFP 时提供默认频率。开关不代表注释完成。
- roh：enabled、af_file（tabix 索引文件：CHROM/POS/REF,ALT/AF）、genetic_map（bcftools 格式），gt_phred；WES 额外需要 wes_policy_validated=true 及实际验证材料。
- wes_cnv：enabled、intervals、ploidy_model、cnv_model、model_manifest。case 和 model_manifest 的 build/capture_kit/library_protocol/sequencing_platform 须一致；模型路径必须一致。tools.gcnv_python 指向与 GATK 匹配的 Python，导入失败会阻断。
- wgs_sv：enabled、exclude、discovery_subcommand=sr（DELLY2.6.0）。旧版 call 接口需锁版本。
- qc.parentage_verified 表示已完成的外部核验事实，必须保留来源；本版不能用用户填 true 代替实际亲缘检测。

## 命令

```
python3 scripts/genomeflow.py resources --manifest examples/resources.local.json --out resource_check.json
python3 scripts/genomeflow.py plan --case examples/synthetic.case.json --out plan.json
python3 scripts/genomeflow.py run --case examples/synthetic.case.json
python3 scripts/genomeflow.py report --run-dir runs/synthetic-singleton
python3 -m unittest discover -s tests -v
```

数据库替换：`scripts/replace_resource.py` 需要真实 HTTPS 下载地址及数据/索引供应方校验值；下载到新位置、校验摘要、全量 gzip 解码、检查 TBI 越界后才发布。失败不启用。原损坏 dbNSFP 不因工具存在而自动被修复。

下载器使用持久 `.part` 和摘要绑定的状态文件；网络中断可用相同命令续传，临时链接过期后可更换同一文件的新链接。服务端忽略 Range 时重新下载，禁止把完整响应追加到残片。摘要不符保留文件供排查，但必须换新目标路径重新下载。链接可通过 `--url-env DBNSFP_URL --index-url-env DBNSFP_INDEX_URL` 读取环境变量，避免写入命令参数及校验记录。供应方数据与索引摘要均必需；成功后仍需跨染色体查询验证并更新资源清单。

`lock_environment.py` 导出各环境的 conda 精确包列表及执行文件哈希；资源 SHA256 是本地指纹，不能冒称供应方校验通过。跨平台不能直接使用 osx-arm64 精确环境锁。

## 一手依据

- https://gatk.broadinstitute.org/hc/en-us/articles/360035531152--How-to-Call-rare-germline-copy-number-variants
- https://github.com/dellytools/delly
- https://samtools.github.io/bcftools/howtos/roh-calling.html
- https://www.clinicalgenome.org/tools/clingen-variant-classification-guidance/

## 本机 dbNSFP 5.4a

2026-10-08 安装的 GRCh38 完整变异库：`/Volumes/T9/genomics/refs/annot/dbNSFP/5.4a/dbNSFP5.4a_grch38.gz`，配套 `.tbi`。`raw/` 保留发行包内全部染色体、基因表、列定义及查询程序。完整性和查询记录见同目录 `installation.json`。染色体命名为 `1..22,X,Y,M`，第 2 列为 GRCh38 1-based 坐标。

使用 `/Users/peter/miniforge3/envs/trio/bin/tabix <数据库路径> 1:102939051-102939051` 查询后，按 REF/ALT 精确匹配并按表头取列。数据缺失 `.` 不转为零；gnomAD4.1_joint_AC/AN/AF 与 gnomAD4.1_joint_flag 应一起审核。dbNSFP_POPMAX_AF 是跨来源最大值，不能作为 gnomAD 专属总体频率。flag 的 `.` 在发行说明中兼指 PASS 或未收录，不能单凭它认定 PASS。库外变异、Indel 或无记录不能直接解释为人群中不存在。本文件不是 ANNOVAR 专用数据库，不替换 `hg38_dbnsfp47a.txt`。

## dbNSFP 批量自动接入

执行原有 `run --case case.json` 即可。病例配置引用含 `dbnsfp54` 的资源清单时，自动插入 `snv.dbnsfp`，不需要手工注释或改动样本顺序。单人/家系及 FASTQ、BAM、VCF 入口共用调用后这一步。数据库不可用、数据/索引 SHA256 与清单不符、查询报错或产生警告时阻断候选步骤。若此次明确跳过，设置 `annotation.dbnsfp=false`，并使用另一套有来源的频率配置。

可运行示例见 `examples/dbnsfp-trio.case.json`，输入为公开位点与合成家系基因型，仅用于程序演示。

推荐配置片段：

```json
{
  "resources": "/Users/peter/.codex/skills/prenatal-trio-genome-analysis/examples/resources.local.json",
  "annotation": {"snpeff": true, "snpeff_heap": "8g", "dbnsfp": true},
  "frequency": {"source": "dbnsfp"},
  "tools": {"tabix": "/Users/peter/miniforge3/envs/trio/bin/tabix"}
}
```

此为合并到完整病例配置的片段；保留原有工具、样本、参考序列和输入路径。

输出在 `steps/snv.dbnsfp/`：

- `annotated.vcf`：保留所有输入行、ALT 顺序、FORMAT 和样本基因型。新增 Number=A 的 `GF_DBNSFP_STATUS`、`GF_DBNSFP_AF`、`GF_DBNSFP_ROWS`。查询状态分别为 matched、absent_from_dbnsfp、not_supported。Indel/MNV/符号等位及范围外 contig 不按数据库缺失解释。
- `dbnsfp.sqlite`：每个输入等位基因一个索引项；保存全部匹配原始行的全部 508 列，采用 zlib 压缩。多氨基酸后果行全部保留。可用 `genomeflow.dbnsfp.Evidence.get(chrom,pos,ref,alt,full=True)` 读取完整原始证据。
- `summary.json`：版本、字段、来源、匹配及频率状态统计。技术报告和评级交接保留来源清单与候选对应的转录本、MANE、REVEL/CADD/AlphaMissense 等原始值；不自动取最高分，也不跨转录本选值或赋 ACMG 代码。

`frequency.source=dbnsfp` 使用 **gnomAD4.1_joint_AF**，不是 POPMAX/FAF。仅当各匹配行 AC/AN/AF 一致、AN>0、数值及比例有效且 region flag 为 `.` 时提供可用于研究筛选的 AF；flag 本身仍不独立证明 PASS。缺失、冲突和区域标志异常时保留原始值供复核，筛选频率为未知。没有 dbNSFP 记录不等于 gnomAD 未收录，不自动赋 PM2。显式配置其他频率字段时继续使用该来源，同时保留 dbNSFP 证据。

无 snpEff ANN 但有 dbNSFP 匹配的 SNV 可作为待复核候选保留，携带 annotation_unavailable 标志；与主要后果注释不同的匹配保留转录本复核标志。该行为不代表 dbNSFP 能替代完整后果注释。

独立批量注释入口（输入应已规范化且确认 GRCh38）：

```bash
python3 scripts/genomeflow.py annotate-dbnsfp --input normalized.vcf.gz --database /Volumes/T9/genomics/refs/annot/dbNSFP/5.4a/dbNSFP5.4a_grch38.gz --tabix /Users/peter/miniforge3/envs/trio/bin/tabix --out dbnsfp-output
```

独立入口检查索引及查询；完整 `run` 还会将数据与索引的 SHA256 对照资源锁。输出目录必须为新目录。默认每批 500 条 VCF 记录，可用 `--batch-size` 调整独立入口；内存不随全量输入增长。WGS 规模性能和临床检测性能仍需单独验收。

实现依据：[tabix BED 区域查询](https://www.htslib.org/doc/tabix.html)、[dbNSFP 转录本相关预测值说明](https://www.dbnsfp.org/blog/missing-prediction-scores-after-upgrade/)。
