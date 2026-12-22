# 收口脚本与 CNV 证据门控回归测试

这组测试锁住 `98_sanity_check.sh`、`99_manifest.sh` 的 Trio / Quad / Singleton
产物契约、`cnv_evidence_gate.py` 的临床辅助 CNV 证据门控，以及 WES 外显子覆盖提示
与 WGS Delly 封装的命令/转换契约。
**所有病例都是程序临时生成的合成夹具**，不读取真实 fastq/BAM/VCF、
不调用比对或变异检出工具；`bcftools` 和工具版本输出使用测试桩，因此可在没有
conda 环境的机器上运行，也不依赖 `/Volumes/T9`。

从仓库根目录运行：

```bash
python3 -m unittest discover -s pipeline/tests -v
```

当前 **34 项** = 模式/清单 15 + CNV 门控 6 + WES 覆盖提示 5 + WGS Delly 5 + 技能同步检查 3。

模式/清单部分（15 项）覆盖的合同：

- 三种模式的健康夹具都能通过 `98_sanity_check.sh`；
- Trio/Quad 需要正确的父母样本、somalier pairs 和 PED；Quad 必须读
  `qc/somalier_quad/quad.pairs.tsv`，不能误用旧的 `trio.pairs.tsv`；
- Singleton 只有先证者，不要求 PED/somalier/de novo 标签，且不会因缺父母对照 FAIL；
- Singleton 的 phenotype tier1 合法为空时须告警，且不能把空集误报成“候选全在 panel 内”；
- Singleton 的 VCF 若仍有三列、或 config 还残留母亲/父亲 ID，必须 FAIL；
- Trio 少一对亲子关系、非法 `FAMILY_MODE`、`VCF_PREFIX` 不匹配必须 FAIL；
- WGS（`ASSAY=WGS`）下 Trio / Quad / Singleton 在 3,100,000 条合成记录时都通过
  `98` 的 WGS 量级区间，不再被 WES 的 20,000–120,000 阈值误拦；
- 仍标 `ASSAY=WGS` 但只有 20,005 条时必须被 WGS 区间判 FAIL，证明不是简单放宽所有阈值；
- `99_manifest.sh` 按模式写 `family_mode/vcf_prefix`，Singleton 只写先证者；
  Quad 同时写第二子代及其 FREEMIX；Singleton 不读残留的 Trio 注释或 MCC 文件；
- manifest 输出是合法 JSON，`variant_count_annotated` 与对应模式的注释 VCF 一致。

这属于“收口层契约测试”：它不能替代真实数据的 end-to-end 运行，也不验证 GATK/bcftools
的真实变异检出性能。新增模式字段或改变 filenames 时，先更新夹具再运行全套。

WGS 夹具不会真的写数百 MB 的 VCF：fake `bcftools` 按环境变量
`FINALIZATION_LOGICAL_ROWS=3100000` 流式产生相同结构的合成行，只用于验证
`98` 的 WGS 分支、计数与阈值；真实 WGS 的变异调用质量、性能和数据库频率仍须
由真实数据或独立基准验证。`98` 对注释 VCF 的多个计数已合并成一次 `awk` 扫描
（WGS 3–8 百万行时不重复整表扫五次）。WGS 夹具直接验证 `98`，未额外跑 99；
manifest 的字段逻辑已由 WES 模式的三种家系夹具覆盖。

## CNV 证据门控（6 项）

`test_cnv_evidence_gate.py` 使用标准库临时 TSV 调用真实 `cnv_evidence_gate.py`：

- `confirmed_by_orthogonal` 必须带 `confirmation_method` + `confirmation_evidence`；
  只有它在 `cnv_confirmed_for_acmg.tsv`，可进正式 CNV 五段式评分；
- `screen_positive_unconfirmed`（包括无同批 PoN 的 WES 深度提示）只能进
  `cnv_professional_pending.tsv`，不能出现在 ACMG handoff；
- `not_callable`、`no_screen_signal_under_limitations` 各自映射“不可评估/未筛到”，
  不能写成“排除 CNV”；`refuted_by_orthogonal` 留否定记录；
- 额外测量列（如 depth_ratio/zscore）原样保留；
- `confirmed` 缺方法/证据、未知状态、非法坐标、非 GRCh38、非 DEL/DUP、重复
  `cnv_id`、混病例、缺必需列，都必须非零退出且不写输出；
- 只有未确认行时门控退出 0（合法候选输出），但 stderr 明确提醒不得启动正式评分。

门控的这些测试只证明证据分类和交接约束，不代表任何真实 CNV 的检测性能。
临床辅助定位下，AlphaGenome 不接入临床链条；专项策略见
`references/cnv-sv-and-alphagenome.md`。

## WES 外显子覆盖提示（5 项）

`test_wes_exon_coverage_hint.py` 用合成 refGene、mosdepth 5 列 region 表和临时目录：

- `prepare` 每基因选 CDS 最长转录本，写 `GENE|E###` BED 和 metadata；缺基因报错；
- Trio 中连续两个低覆盖外显子→DEL、连续两个高覆盖→DUP，均
  `screen_positive_unconfirmed`；单外显子偏离不算候选、全低覆盖为 `not_callable`；
- Trio 的 `family_observation`、WES Singleton 无父母观察、Quad 包含 sibling；
- WES 候选经 `cnv_evidence_gate.py` 后 confirmed 仍为 0、只进专业版待验证；
- 缺父母/多传父母等角色与模式不符会被拒绝。测试不验证真实 CNV 灵敏度。

## WGS Delly 转换与封装（5 项）

`test_wgs_delly.py` 用 fake `bcftools`/sidecar 事件表和 `DRY_RUN=1` 验证：

- `delly_to_cnv_candidates.py` 对 `%INFO/SVTYPE`、`%INFO/END`、全部样本 GT 的查询；
  只从 PASS、有 alt carrier 的记录产生候选；`DEL/DUP` 常染色体行进 CNV gate 表，
  `INS/INV/BND` 留 SV 表，非 autosome、非 PASS、无 carrier 不进；全部未确认；
- `wgs_delly_wrapper.sh` 在 Trio/Quad/Singleton 下用 `.final.cram` 路径，生成一条
  `delly sr` 与每样本一条 `delly cnv -m germline`，用 `filter -f germline -p`，
  绝不生成 Delly 2.6 已不存在的 `call` 子命令；
- `ASSAY=WES`、缺 CRAM 会被拒绝；缺输入不生成输出。

这些仅是工具契约和命令组装测试：没有真实 WGS CRAM，也没有实际跑 Delly。真实
检测灵敏度、特异度、性能仍需真正 WGS 数据。X/Y CNV 默认跳过。

## 双技能入口与同步检查（3 项）

`test_skill_sync.py` 调用 `scripts/check_skill_sync.py`，验证：

- 仓库的 `skill/`（Antigravity 入口）与 `skill-dsh/`（DSH overlay）都通过名称/
  版本/共享 reference/共享脚本/核心临床 CNV 状态词检查；
- `--installed` 能把 DSH overlay 与本机安装逐文件 SHA-256 对比，并能发现一方被改；
- DSH 专用术语（如 `DSH`、`genomeflow`）误入 Antigravity 入口时会失败。

同步检查不会自动覆盖安装副本；发现差异由维护者审查后手工同步。覆盖层说明见
仓库根 `skill-dsh/README.md`。
