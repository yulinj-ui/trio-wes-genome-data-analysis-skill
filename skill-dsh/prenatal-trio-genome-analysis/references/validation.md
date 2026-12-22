# 验证状态与限制

版本 2.0.1-dev；当前是开发验证版。不可将软件回归、官方演示运行或合成 truth 当作真实临床验收。

## 已完成的验证类别

详见 `validation/acceptance.json`：P0 单元回归、真实 bcftools 规范化/候选流程、DELLY 官方演示小样本的 SV/CNV 运行、bcftools ROH 合成区段检测、报告状态输出。已安装评级技能独立运行 445 项离线回归通过，其结果只说明原评级引擎软件回归。

- dbNSFP5.4a：2026-10-08 已安装到 `/Volumes/T9/genomics/refs/annot/dbNSFP/5.4a/`。25 条染色体、508 列、91,571,221 行、88,997,148 个独立 SNV；全部 ZIP CRC、源 gzip CRC、tabix 全表索引及 50 次首尾记录查询通过。已记录本地 SHA256；未提供供应方摘要，不能称为供应方哈希认证。旧 5.3.1a 截断副本仍禁用。已自动接入批量注释、候选、技术报告和评级交接。新增边界测试及真库小样本验证见 `validation/dbnsfp-integration/verification.json`；WGS 规模性能和临床检测性能仍未验收。

- dbNSFP 自动接入：54 项回归测试通过；真实 5.4a 数据库与 GRCh38 snpEff 的 6 条 VCF/8 个 ALT 合成 trio 全链路通过；逐等位直接 tabix 对照一致。另用真实线粒体位点验证多后果行和 chrM/MT 别名，不代表线粒体诊断流程验收。snpEff 本机启动器默认 1 GB 堆不足，已改为可配置 8 GB 并实跑通过。

## 尚待完成

- WES gCNV：需匹配试剂盒的 reference cohort/model。当前机器现有 trio 环境不具备 gcnvkernel；Bioconda0.9 的依赖含 MKL 等，未强行改动现有环境。建议用官方匹配版本 Linux 环境并记录镜像 digest；本版 CASE 命令接口未完成真实样本验收。
- GIAB：缺本次流程对应的 benchmark reads/calls、truth VCF/BED；适配器可运行 RTG vcfeval，但未宣称 GIAB 通过。
- CNV/SV：缺经正交验证的不同类型/大小/外显子数病例。官方演示检出缺失不代表全基因组敏感性达标。
- ROH/UPD：合成 ROH 验证不验证 UPD 亲本来源和异源单亲二体。WES 标记稀疏阈值待验证。
- FASTQ→报告、亲缘/MCC、MNV 联合重注释、低 VAF 检测限、高同源区域、临床 PDF 正文和真实致病性证据检索尚未端到端验收。
- 命令使用串行依赖图，未迁移至 Nextflow/Snakemake，也未提供生产环境调度和大队列规模性能验证。

## 验收输入与指标

GIAB 需相同 build、样本和 confident regions，SNV/Indel 分开，按难区分层：

```
python3 scripts/genomeflow.py benchmark-giab --truth truth.vcf.gz --calls query.vcf.gz --bed confident.bed --sdf reference.sdf --sample HG002 --out benchmark-output
```

reference.sdf 由相同 FASTA 的 RTG format 生成。输出指标不自动判验收通过，预先约定的 assay 性能目标及审核记录另存。

CNV/ROH 区间描述性比较：五列 0-based 半开 BED：chrom/start/end/sample/type；类型如 DEL、DUP、ROH。匹配采用同样本/类型的 reciprocal-overlap 与一对一最大匹配，重复 call 不重复算 TP。

```
python3 scripts/genomeflow.py benchmark-intervals --truth truth.bed --calls query.bed --reciprocal 0.5 --out metrics.json
```

该指标不覆盖 INS/BND、UPD 亲本来源、拷贝数正确性、断点精度或临床意义。真实性能应按 WES/WGS、家系模式、变异类别及大小分别验收。
