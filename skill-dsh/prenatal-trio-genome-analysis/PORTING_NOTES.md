---
title: prenatal-trio-genome-analysis — DSH 移植说明
kind: porting-notes
---

# 移植说明:Claude Code → DeepSeek Harness

本文件记录本技能从 Claude Code 移植到 DeepSeek Harness(DSH)所做的全部改动、验证结果与运行前提。**它不是技能指令的一部分**,只在维护本技能时阅读;`SKILL.md` 不引用它。

## 一、移植结论

| 项目 | 结果 |
|---|---|
| 移植日期 | 2026-09-28；2026-11-18 并入 2.0.1-dev 确定性后端 |
| 源 | `~/Library/CloudStorage/Dropbox/工作文件筐/claude code working zone/.claude/skills/prenatal-trio-genome-analysis/` |
| 目标 | `default-workspace/.dsh/skills/prenatal-trio-genome-analysis/` |
| 方式 | 适配式移植(改专有引用,医学内容不动) |
| 可发现性 | ✅ 复制后即被 DSH 会话目录发现(无需重启) |
| 医学内容 | 未改动(除阶段⑥一处为澄清加载方式来龙去脉的必要改写) |
| 能否实际运行 | ⚠️ 取决于会话文件沙箱是否放宽,见第四节 |

**两个 skill 体系格式兼容**:两者都要求 `<name>/SKILL.md` + YAML frontmatter 的 `name`/`description`。DSH 由 `@deepseek-ai/dsh-skill-filesystem` 扫描,根目录 rank 为 `<projectRoot>/.dsh/skills`(100)、`<projectRoot>/.agents/skills`(200)、`customSkillDirs`(300)、`<dshHome>/skills`(400)。因此本技能放在**工作区**内即可生效,无需写入 `~/.dsh/skills`。

## 二、文件清单

来源目录中的 4 个 `SKILL.md.bak.*` 历史备份**未移植**(它们是 Claude Code 侧的编辑快照,不含 DSH 相关内容)。

```
.dsh/skills/prenatal-trio-genome-analysis/
├── SKILL.md                              # 适配后的编排层(源 37,731 字节)
├── PORTING_NOTES.md                      # 本文件(DSH 新增)
├── references/
│   ├── pipeline-runbook.md               # 原样复制,md5 一致
│   └── difficult-case-mining.md          # 原样复制,md5 一致
└── scripts/
    └── report2pdf.py                     # DSH 新增副本 + 沙箱诊断守卫
```

## 三、逐处改动

### 3.1 阶段① 读材料方式

- **原文**:「用 pdf 技能读 PDF,用视觉读截图」
- **改为**:「PDF 用 read 工具直接读;截图用 read_image 工具读」,并提示这些文件若在沙箱外会被拒绝访问
- **原因**:DSH 会话中没有名为 pdf 的技能;DSH 的读图工具是 `read_image`。DSH 的 `read` 工具可直接解析 PDF 文本。

### 3.2 阶段① 核对关卡 1 的工具名

- **原文**:`AskUserQuestion`
- **改为**:`` `ask_user_question` ``
- **原因**:DSH 的工具名为 snake_case。该关卡是硬门控,工具名写错会导致核对被静默跳过。

### 3.3 阶段⑥ 跨技能引用 `gene-variant-pathogenicity`

- **原文**:指定权威副本为 `~/.claude/skills/gene-variant-pathogenicity/`(Dropbox 软链接),并与同名插件版 `anthropic-skills:gene-variant-pathogenicity` 比较新旧、以个人版为准
- **改为**:直接说明该技能已挂载在本 DSH 会话中、按目录名称调用即可,并强调**判读必须真实加载技能,不得凭记忆套用 ACMG 条款**
- **原因**:①`~/.claude/...` 与 `anthropic-skills:` 插件命名空间在 DSH 中都不存在;②用户机器上 `~/.dsh/skills/gene-variant-pathogenicity/` 已存在同名技能(即那条比较规则的结论已是"用这一份"),再保留会让模型去寻找不存在的路径。**技能版本新旧的判断责任随之转移:DSH 侧以 `~/.dsh/skills/gene-variant-pathogenicity/` 为准,该技能的更新由用户自行同步。**

### 3.4 阶段⑥ 并行子代理

- **原文**:「并行开子代理(Agent 工具)独立判读」
- **改为**:「用 subagent 并行独立判读(每个子代理在自己的上下文里加载该技能)」
- **原因**:DSH 对应工具为 `subagent`;补充"子代理需自行加载技能"是因为 DSH 子代理不继承本会话已加载的技能正文,只看到技能目录,必须显式加载。

### 3.5 `report2pdf.py` 的调用方式

- **原文**:裸写 `python3 ${TRIO_PIPELINE_DIR}/scripts/report2pdf.py`,未处理变量为空的情形
- **改为**:用 `${TRIO_PIPELINE_DIR:-<默认流水线路径>}/scripts/report2pdf.py`,并补上说明:脚本在本技能 `scripts/` 内另有副本可作兜底
- **原因**:源环境里 `TRIO_PIPELINE_DIR` 由 shell 配置提供;本机实测该变量在非交互 shell 中**并未设置**,裸写会展开成 `/scripts/report2pdf.py` 而落到错误路径。

### 3.6 新增「运行环境前提」一节(开工第一件事)

DSH 的文件沙箱是 Claude Code 没有的硬约束,因此在文件靠前位置(硬件门槛之前)新增一节,要求开工先确认:沙箱是否放宽、`report2pdf.py` 是否可达、本机既有资产是否在位。**这是本次移植最关键的一处补充**,原因见第四节。

### 3.7 新增沙箱告警(PDF 交付段)

在「输出规范」的 PDF 段落后追加告警:沙箱未放宽时该步骤必然失败,且**不得**改用 HTML/CSS、pandoc、LaTeX 现搓替代流程(同样过不去)。

## 四、运行前提:文件沙箱(最重要)

DSH 默认文件策略是 `workspace-write`:**除会话工作区外一律硬拒绝读写,且不弹确认**。而本技能的核心动作全部在工作区之外:

| 需要访问 | 典型路径 | 用途 |
|---|---|---|
| 病例材料 | `~/Library/CloudStorage/Dropbox/工作文件筐/` | 病历、超声、既往报告 |
| 病例数据 | `~/Library/CloudStorage/Dropbox/Mac/Documents/待分析基因组/` | VCF 等 |
| 测序数据与外置盘 | `/Volumes/T9/genomics/` | fastq/BAM/CRAM、参考库、结果 |
| 流水线脚本 | `~/Library/CloudStorage/Dropbox/工作文件筐/claude code working zone/高弘trio-pipeline/` | `config.sh`、`00`–`05` |
| conda 环境 | `~/miniforge3/envs/trio/`、`~/miniforge3/envs/java/` | bwa-mem2/GATK4/snpEff 等 |

**处理方式(二选一)**:

1. **放宽会话文件策略**(推荐)。改到 `danger-full-access`。不推荐逐个路径开白名单——本技能的路径集合随病例变化,白名单一定会漏。
2. **把病例数据放进工作区**。即把待分析的病例材料与测序数据复制/软链到 `default-workspace/` 之下,`workspace-write` 即可满足。适合单病例、数据量可控的场景;WES trio 的中间产物(60–90 GB)不适合这样搬。

> 该策略属会话配置,需由用户在 DSH 侧调整。技能只负责在动手前查清并说明,**不得默默降级**。

### 实测确认(2026-09-28,`workspace-write` 下)

| 操作 | 结果 |
|---|---|
| 写 `~/.dsh/skills/` | ❌ `Operation not permitted` |
| 读源目录 `工作文件筐/...` | ✅ 可读(但这是平台侧放行的个例,不可依赖) |
| 写工作区 | ✅ |
| 执行 `python3`、`sysctl`、`env` | ✅ |
| `ps`、`/bin/*` | ❌ 被拦 |
| 无头 Chrome 打印 PDF | ❌ 被信号 5(SIGTRAP)杀死 |

**PDF 是硬依赖**:即使病例数据全部搬进工作区,**PDF 交付仍然过不去**——无头 Chrome 需要自建 Crashpad/profile 目录并做库校验,沙箱会杀死进程。不要指望用别的转换路线绕过,`report2pdf.py` 已内置守卫会明确报出这一点。

## 五、验证记录

| 验证项 | 结果 |
|---|---|
| frontmatter 可解析(`name`/`description`) | ✅ DSH 已把本技能列入会话目录 |
| `references/*.md` 与源 md5 一致 | ✅ 未改动 |
| `SKILL.md` 医学内容未改动 | ✅ 仅 5 处专有引用 + 2 处新增说明段 |
| `report2pdf.py` 语法 | ✅ `python3 -m py_compile` 通过 |
| `report2pdf.py` 依赖在位 | ✅ Chrome、PyMuPDF 1.28.0、markdown 3.10.3、Python 3.13 |
| `report2pdf.py` 端到端 | ⚠️ 沙箱内按设计失败并给出明确诊断(退出码 1);放宽后应通过 |
| 沙箱内残留检查 | ✅ 测试产物已清理,工作区仅余 `.dsh/` |

## 六、维护须知

1. **单一真源**:源 skill 仍在 `工作文件筐/claude code working zone/.claude/skills/`。**日常编辑请改源目录,改完重新复制到本目录**,不要两边各改一份——工作区在 Dropbox 内,分叉编辑会导致两个版本静默漂移。
2. **回迁提示**:本目录内的改动(尤其是第五节那些守卫)若要回到 Claude Code 侧,需确认其沙箱/工具名语境是否成立——`ask_user_question`、`subagent`、`read_image` 这些名字在 Claude Code 里并不存在。
3. **重新同步的最低成本做法**:复制 `SKILL.md` 与 `references/` 后,重做第三节列出的 5 处改动(可对照 `PORTING_NOTES.md` 的 diff 描述)。
4. **`gene-variant-pathogenicity` 的版本**:本技能依赖它做变异评级。它在 DSH 侧的副本是 `~/.dsh/skills/gene-variant-pathogenicity/`,与本技能是**两个独立安装**;只同步其中一个会出现评级规则与编排流程版本不一致。
5. **本机资产路径**:第三节 3.5 与第四节写入了本机绝对路径。换机器时这些默认值要同步更新,否则 PDF 兜底与资产自检会指向不存在的目录。


---

# 八、2026-11-18 合并 2.0.1-dev 确定性后端

交接包 `三项技能完整交接包/原始技能/prenatal-trio-genome-analysis/` 是 Codex 侧 **2.0.1-dev** 确定性程序包，与本目录 2026-09-28 的散文编排移植版**不是同一代**。按用户 2026-11-18 决定采用**合并**：保留现有编排层与全部 DSH 适配，另接入确定性后端。

## 8.1 新增内容（全部来自上游包，逐字节复制）

| 路径 | 内容 |
|---|---|
| `genomeflow/`（10 个模块） | 确定性流程实现 |
| `scripts/genomeflow.py`、`check_environment.py`、`lock_environment.py`、`replace_resource.py` | 入口与资源工具 |
| `references/workflow.md`、`workflow-detail.md`、`validation.md`、`codex-adaptation.md`、`local-assets.json` | 输入契约、细节、验证状态、Codex 适配说明 |
| `examples/`、`tests/`、`locks/`、`validation/` | 合成示例、54 项单测、环境锁、验收记录 |
| `original/upstream-2.0.1-dev/SKILL.md` | 上游主入口存档（只作追溯，不执行） |

已存在的 `references/difficult-case-mining.md`、`pipeline-runbook.md`、`scripts/report2pdf.py` 未覆盖（前两者与上游包逐字节一致）。

## 8.2 `SKILL.md` 的改动

| # | 改动 | 原因 |
|---|---|---|
| 1 | frontmatter 增 `metadata.version=2.1.0-dsh` 与合并来源 | 版本可追溯；`name`/`description` 未改，触发语义不变 |
| 2 | 角色与定位段补一句指向确定性后端 | 让两层关系在开头即明确 |
| 3 | 新增「确定性后端：genomeflow」整节 | 给出命令、状态词表、频率四态、`rating_handoff` 不是账本、资源锁不可跨平台、两层取舍 |

原有五道硬门控、六阶段、三类变异清单、沙箱前提、PDF 守卫**一字未改**。

## 8.3 合并后实测（2026-11-18）

| 验证项 | 结果 |
|---|---|
| `python3 -m unittest discover -s tests` | ✅ 54 项全通过（1.2 s） |
| `python3 scripts/genomeflow.py --help` | ✅ 子命令齐全 |
| `plan --case examples/synthetic.case.json` | ✅ 退出码 0，产出 plan.json |
| SKILL.md 内部引用文件 | ✅ 全部存在 |
| 真实病例 FASTQ→报告 | ❌ 未运行（无真实数据，且不在本次范围） |

## 8.4 备份与回滚

- 合并前快照：`<workspace>/prenatal-trio-backup-20261118/`（5 个文件，与合并前逐字节一致）
- 回滚：把该目录内容复制回本目录即可；或删除 8.1 列出的新增路径并还原 `SKILL.md`
- 上游 2.0.1-dev 原包仍在 Dropbox 交接包内，可随时重新取用

---

# 九、2026-12-22 同步上游 Antigravity v2.0（DSH 2.2.0）

## 9.1 来源与版本

| 项目 | 值 |
|---|---|
| 上游仓库 | <https://github.com/yulinj-ui/trio-wes-genome-data-analysis-skill> |
| 拉取 commit | `d8454d1e9dd7a58eee847137365151471c08dd15`（`main`，2026-12-22T13:10:05+08:00） |
| 提交标题 | `feat(skill): migrate and upgrade prenatal-trio-genome-analysis for Antigravity v2.0` |
| 上游 skill 版本 | `2.0.0-agy`（`skill/plugin.json`） |
| 本机安装 skill | `2.1.0-dsh` → **`2.2.0-dsh`** |
| 本地工作副本 | `<workspace>/github-skill-migration/trio-wes-genome-data-analysis-skill/` |
| 本机流水线仓库 | `~/Projects/trio-wes-genome-data-analysis-skill`，迁移时 HEAD 与上游同一 commit；随后按用户指示加了 §10 的本地补丁（未 commit/push）；病例 `config.sh` 未改 |
| 备份 | `<workspace>/skill-backup-prenatal-trio-genome-analysis-20261222/`（66 文件，修改前完整的 2.1.0-dsh） |

**移植策略是“合并”不是整目录覆盖。** 上游 v2.0 把 Antigravity 侧的 main SKILL 精简为 127 行，
并新增全模式、CNV/SV 与交接手册；本机前版 2.1.0-dsh 仍有五道硬门控、三类变异清单、
双交付物、质控/静默失效排错和 `genomeflow` 确定性后端。直接覆盖会丢掉这些 DSH 既有安全能力，
因此保留前版骨架，合入 v2.0 的新能力与上述文档。

## 9.2 主要改动

1. **frontmatter**：`description` 改为 Trio/Quad/Singleton、可选 mtDNA、CNV/SV、疑难挖掘和
   并行 ACMG/CNV；新增 `upstream_repo/version/commit/synced_at`，版本 `2.2.0-dsh`。
   DSH 当前会话已在编辑 description 后刷新技能目录，说明新触发描述已被加载器接受。
2. **主 SKILL**：
   - 保留五道硬门控（亲缘/嵌合/相位/覆盖/知识来源）、A1/A2、三类变异清单、患者版与专业版；
   - 接入 `FAMILY_MODE`（trio/quad/singleton）及可选 mtDNA，补齐各模式步骤和报告代价；
   - 核对关卡增加样本/胎次映射、模式、panel scope；身份核验用 `00a_preflight.sh` 优先；
   - 更新 MCC 以 VerifyBamID2 FREEMIX 为主，Quad 两个子代分别做，Singleton 明示无对照；
   - 修正“SpliceAI SNV+indel 已接入”与当前本机只有 SNV 库的矛盾；AlphaGenome 改为条件可用；
   - 阶段⑥改用 DSH `subagent` 语义（最多 8 个、同回合、子代理先加载
     `gene-variant-pathogenicity`），不沿用 Antigravity 的 `invoke_subagent`/`run_workflow`；
   - 删除旧 Dropbox PDF 默认路径，改为 `$TRIO_PIPELINE_DIR` 回退到本机
     `~/Projects/trio-wes-genome-data-analysis-skill/pipeline`；加入密码占位说明；
   - 患者版模板提醒：非产前/非胎儿场景不能硬套妊娠与再次怀孕措辞。
3. **新增 `references/cnv-sv-and-alphagenome.md`（DSH 版）**：Delly WGS SV/CNV 命令、
   WES mosdepth 家系归一化深度筛查、正交验证和证据边界。明确 WES 单家系阈值只是线索，
   不能直接确诊 CNV；AlphaGenome 当前 DSH 无工具，未运行须写明。
4. **新增 `references/pathogenicity-handoff.md`（DSH 版）**：`source=internal_pipeline`、
   dbNSFP 4.7a 初筛 vs 5.4a 精评、脱敏上下文包、并行规则、主代理交叉复核、PDF 路径。
5. **`references/difficult-case-mining.md`**：保留原 158 行细节并加入 v2.0 的 CNV/SV、
   Delly、WES 深度、AlphaGenome 条件、脚本入口与 3-C；更新 WES/WGS 覆盖决策表。
6. **`references/pipeline-runbook.md`**：顶部加 2026-12-22 全模式入口（Trio/Quad/Singleton/
   mtDNA、DSH 后台 job 语义、当前资产快照、T9 空间实测）；旧四人家系和排错细节保留；
   更新 CNV 前提与旧 Dropbox 路径/6-fastq 的 Trio-only 表述。
7. **第一轮迁移未改**：`genomeflow/`、`tests/`、locks/examples、`scripts/genomeflow.py`、
   `scripts/report2pdf.py`、`original/` 等确定性后端；也不更改 `gene-variant-pathogenicity`。
   同日后一项用户指示已在本机 `~/Projects` 流水线仓库修复 Singleton 收口并添加夹具，见 §10。

## 9.3 验证与已知缺口

| 验证 | 结果 |
|---|---|
| 修改前备份逐字节比较 | ✅ 66 文件一致 |
| 修改后 `python3 -m unittest discover -s tests` | ✅ 54 项通过 |
| `SKILL.md` YAML frontmatter（name/description/metadata） | ✅ 可解析 |
| SKILL 中相对链接、所需参考文件 | 见本次验收记录；所有目标存在 |
| `~/Projects/.../pipeline/scripts/*.sh` `bash -n` | ✅ 全部语法通过（静态检查，不是运行结果） |
| DSH 技能目录刷新 | ✅ 新 description 已出现在本会话目录 |
| 真实病例 FASTQ→报告 | ❌ 未运行，不在本次迁移范围；“技能可加载”不等于真实检测性能已验证 |
| AlphaGenome | ❌ DSH 当前技能目录与 profile 未发现，本副本已改为条件可用并写未运行限制 |
| Singleton 收口脚本 | 第一轮迁移时静态审查发现 `98_sanity_check.sh` 仍假定 3/4 样本、读 `trio.*`；`99_manifest.sh` 仍固定读 `trio.annot.vcf.gz` 并期望父亲/母亲。**随后已按用户指示修复并加入夹具（初批 11 项，后补 WGS 至 15 项），见 §10；当前状态以 §10 为准。** |

**留给上游/下一版的建议**（第一轮迁移时尚未修改；第 1、2 项随后在 §10 完成）：

1. 修 `98_sanity_check.sh` / `99_manifest.sh` 的 singleton 分支，并加负向测试：错把 singleton 当 trio 应 FAIL。
2. 为 Quad/Singleton 和新增 CNV/SV 分支加端到端合成夹具；当前只通过 shell 语法检查，不等于运行时正确。
3. WES `mosdepth` 单家系 ratio 被上游写成 `<0.65/<0.15/>1.35` 阈值；应配合匹配捕获/PoN、
   GC/捕获效率、断点及 CMA/MLPA/qPCR 正交确认，不能把筛查信号直接升格为诊断/ACMG 证据。
4. 将 AlphaGenome/Antigravity genomics 依赖声明为可选依赖并提供缺失时的降级路径；
   DSH 侧需要真实安装后才可执行，不能只在文中“已内置”地假定。
5. 继续维护若干已知答案的临床回归病例，并对改动后的候选排序/门控做重复性回归。

**第一轮迁移回滚**：将上述备份目录的完整内容复制回
`.dsh/skills/prenatal-trio-genome-analysis/`；或仅按本节 9.2 逆改。上游 clone 未改，
可随时按 commit 复核。

---

# 十、Singleton 收口修复与三模式合成夹具（2026-12-22，后续补丁）

用户确认先做上一节建议的 A、B 两项。修改对象是本机
`~/Projects/trio-wes-genome-data-analysis-skill`（不是 GitHub 远端）；
当前仅 uncommitted working-tree 改动，未 push。SKILL 版本 `2.2.0-dsh` → **`2.2.1-dsh`**。

## 10.1 脚本修复

### `pipeline/scripts/98_sanity_check.sh`

- 顶层按声明的 `FAMILY_MODE` 明确切换：`trio→NSAMP=3/NEXP_PAIR=3/VP=trio`，
  `quad→4/6/trio`，`singleton→1/0/proband`；未知模式和 `VCF_PREFIX` 不匹配直接退出。
- 主 VCF/注释 VCF 不再写死 `trio.*`：Trio/Quad 用 `trio`（Quad 的抽出 trio VCF），
  Singleton 用 `proband`。
- 单人要恰有 1 个 VCF 样本且等于 `ID_FETUS`，并拒绝 config 里仍有
  `ID_MOTHER/ID_FATHER/ID_FETUS1` 的上一例残留；
  Trio/Quad 仍要求主 VCF 恰 3 个样本、先证者列第一。
- Quad 的 pairs 改读 **`qc/somalier_quad/quad.pairs.tsv`**（02bq 的真实输出）；
  不再错误复用旧 `qc/somalier/trio.pairs.tsv`。Trio/Quad 的配对行数改为
  分别必须等于 3/6，而不是宽松的 >=3。
- Singleton 无父母对照：**不做 somalier 亲缘/PED/de novo 门并明示**（不是静默跳过）；
  不把 Singleton 合法地缺父母做成 FAIL；若结果目录仍有 `trio.ped` 则告警疑似残留。
- 候选表按模式切换：Trio/Quad 用 `candidates.tsv`、`tier1_panel_hits.tsv`；
  Singleton 用 `candidates_singleton.tsv`、`tier1_pheno_hits.tsv`。
  Singleton tier1 可为空并告警，初筛候选用独立行数范围，不再套 Trio 的“严格模型”区间。
- 修复 2026-12-22 测试抓到的 Bash 3.2 多字节变量边界：中文标点紧邻变量时写
  `${FM}` 等，`$FM）` 会被解析成非法变量名 `FM…`。

### `pipeline/scripts/99_manifest.sh`

- 按模式使用正确的注释 VCF：Trio/Quad 为 `trio.annot.vcf.gz`，Singleton 为
  `proband.annot.vcf.gz`；manifest 增 `family_mode`、`vcf_prefix`。
- `samples` 按模式生成：Singleton 只有 `proband`；Trio 是 `proband/mother/father`；
  Quad 追加 `sibling`（`ID_FETUS1`），修复原来漏第四人的问题。
- MCC/FREEMIX 按实际输出读：Trio 的 `qc/verifybamid_fetus.selfSM`；Quad 的
  `qc/vbid_<ID>.selfSM`（先证者与第二子代各一）；Singleton 不读，写
  `fetus_FREEMIX: NA`、`mcc_status: not_applicable_singleton_no_parental_control`。
  仍缺文件时写 `NA`/`not_available`，不把缺失写成已评估阴性。
- 先收完整 header 后用 shell `case` 判断 dbNSFP/SpliceAI 字段，避免
  `bcftools view -h | grep -q` 在 pipefail 下由 SIGPIPE 误判 false。

## 10.2 新增夹具

新增 `pipeline/tests/test_finalization_modes.py`（标准库 unittest）与
`pipeline/tests/README.md`。初批 11 项测试均为临时目录中的合成文件，不读真实病例、
不调用 bwa/GATK；用假 `bcftools` 和工具版本桩，可在无 conda 机器运行。

覆盖：三模式 98 正例；三模式 99 manifest/JSON 样本字段；Singleton 对三样本 VCF
和残留父母 ID 的负向拒绝；Quad 必须读 somalier_quad 文件；Trio pairs 少于 3；
非法 `FAMILY_MODE`；`VCF_PREFIX` 不匹配；Singleton 不读残留 Trio 注释/MCC。
首轮“全部脚本 bash -n”只是语法检查，这轮才首次运行脚本逻辑并得到可重复结果。

## 10.3 验收与我方发现（未越界）

| 命令 | 结果 |
|---|---|
| `python3 -m unittest discover -s pipeline/tests -v`（初批） | ✅ **11/11 通过**（约 18 秒） |
| `bash -n pipeline/scripts/{98_sanity_check,99_manifest}.sh` | ✅ |
| DSH 本技能 `python3 -m unittest discover -s tests` | ✅ 54 项（genomeflow 后端，不变） |
| 真实病例 98/99 重跑 | ❌ 未跑（未触碰真实病例/结果；夹具只验证收口契约） |

**仍待讨论（未在本轮修）**：`s05_singleton_filter.sh` 接收 `${PHENO_PANEL:-}`，但
`config.example.sh` 没导出它，例子也无该文件格式；因此真实 Singleton 的
`tier1_pheno_hits.tsv` 可能合法为空。本轮 98 对空 tier1 明示告警，不编造命中；
下一步应统一 table 输入契约（推荐基因列表而非把 HPO_FILE 错当 gene→HPO 映射），
再给 s05 加 fixture。CNV/AlphaGenome 未动，按约定下一轮讨论。

## 10.4 追加 WGS 三模式夹具（同日，用户要求补测）

用户指出初批夹具全用 `ASSAY=WES`，要求补 WGS，验证 Trio/Quad/Singleton 不会
被 WES 的 20,000–120,000 变异数阈值误拦。已新增 4 项测试，总数到 **15**：

1. Trio + `ASSAY=WGS` + 3,100,000 条逻辑记录 → `98` 通过，并确认输出走 WGS 区间；
2. Quad（四样本、quad.pairs、抽出 trio 主 VCF）同上 → 通过；
3. Singleton（proband 单样本、无父母对照）同上 → 通过；
4. 仍标 `ASSAY=WGS` 但只有 20,005 条 → 必须 FAIL（下限 3,000,000），
   防止把“WGS 可过”误实现成取消阈值。

实现仍是合成：fake `bcftools` 按 `FINALIZATION_LOGICAL_ROWS` 流式生成 310 万行
相同结构记录（比 WES 多 155 倍），不写几百 MB 的临时 VCF；没有调用真实
bcftools/GATK，不用于声称 WGS 检测性能已验证。`98` 的注释 VCF 四处 grep 计数
已合并成一次 `awk`（同时统计 `ANN=`/`CLNSIG=`/`SpliceAI=`/`hiConfDeNovo`），
避免每次收口对 WGS 注释 VCF 整表读五遍；判定值不变。无 WGS 的 `99_manifest`
新测试，WES 混合三模式已经覆盖其模式/字段逻辑。

验收：全量 `python3 -m unittest discover -s pipeline/tests -v` **15/15 通过**；
原 DSH `genomeflow` 54 项仍通过；真实 WGS 病例未运行。DSH SKILL 版本 `2.2.2-dsh`。

---

# 十一、临床辅助定位下的 CNV 证据门控（2026-12-22 后续共识）

用户确认本流程最终用于**临床辅助**；典型家系 WES 很难拿到同捕获批次正常对照，
可有跨批次已知 CMA 阳性病例但不足以校准阈值。据此把 CNV 定位收窄为
「有限筛查 + 正交确认」，并将 AlphaGenome 移出临床证据链。SKILL 版本
`2.2.2-dsh` → **`2.3.0-dsh`**。

## 11.1 新增可执行门控

`~/Projects/trio-wes-genome-data-analysis-skill/pipeline/scripts/cnv_evidence_gate.py`
（标准库，无新依赖）读取 `$RESULTDIR/cnv/cnv_candidates.tsv`，强制关键证据列：

```
cnv_id case_id family_mode assay genome_build chrom start end cnv_type genes
evidence_status confirmation_method confirmation_evidence source_tool
```

其余 `depth_ratio`/`zscore` 等测量列保留；一张表只能是同一 `case_id`/`family_mode`，
GRCh38，DEL/DUP。输出：

- `cnv_gate_results.tsv`：所有行加 `gate_decision` / `gate_reason`；
- `cnv_confirmed_for_acmg.tsv`：**仅** `confirmed_by_orthogonal`，可给
  `gene-variant-pathogenicity` 做正式 CNV 五段式评分；
- `cnv_professional_pending.tsv`：仅 `screen_positive_unconfirmed`（专业版待验证，
  没有 ACMG 分级/诊断效力，患者版确认前不列）；
- `cnv_excluded_by_validation.tsv`：正交否定的记录；
- `cnv_gate_summary.json`：计数、状态定义和临床策略，无病例明细。

状态：`confirmed_by_orthogonal` / `screen_positive_unconfirmed` / `not_callable` /
`no_screen_signal_under_limitations` / `refuted_by_orthogonal`。confirmed 必须填
`confirmation_method` 与 `confirmation_evidence`；缺任何项、未知状态、跨病例表、
非 GRCh38、非法坐标或非 DEL/DUP 均非零退出且不写输出。

**这修改的是交接/报告契约，不是 CNV 检出算法。** WES 无同批次 PoN 时：
只做候选基因第二打击提示或表型综合征的补检决策，不定义全局 cutoff，不写阴性。
父母深度只辅助来源；已有 CMA 阳性只作跨批阳性对照，不能称为阈值已校准。
旧 upstream `<0.65/<0.15/>1.35` 已明确标为非临床 cutoff。

## 11.2 AlphaGenome 决策

- 官方当前 README（本次查阅）：免费 API 限非商业用途，预测属理论研究、
  **不得用于临床决策**；商业使用另有 Google Cloud 路径。
- 因此临床辅助路径不接入、不调用 AlphaGenome，不进入送检/患者版、PP3/BP4
  或 ACMG/CNV 证据链。之前“本机可用时才补评”的措辞全部收紧为“不进入临床路径”。
- 若以后纯研究探索，须独立目录/结果、用户另行同意、最小化发送变异信息并记录
  模型版本/组织 ontology；当前不实现该集成。补充剪接/非编码证据优先 RNA-seq/minigene。

## 11.3 文档与测试

- 改写 `references/cnv-sv-and-alphagenome.md`：证据状态表、可执行门控命令、
  WES 无 PoN 限定、CMA 阳性只作阳性对照、AlphaGenome 临床禁用。
- `SKILL.md`：临床辅助定位开头明示；阶段⑤/⑥、排序预测项、报告要求同步门控；
  `references/pathogenicity-handoff.md` 的上下文包加 `cnv_evidence_status` 等字段；
  病例挖掘手册去掉 AlphaGenome“可用即补”、明确未确认 CNV 不得送正式评分。
- `references/pipeline-runbook.md`、`pipeline/README.md` 写明 gate 命令与边界；
  `pipeline/tests/README.md` 记录 6 项新门控测试（总测试 21 项）。
- 新增 `pipeline/tests/test_cnv_evidence_gate.py`（6 项）：confirmed 必须方法+证据、
  only confirmed 可进 ACMG、screen 永久只进 pending、各不可评估/未筛到/被否定状态
  不泄漏、额外测量列保留、非法输入拒绝、仅 screen 合法退出但不许正式评分。

**验证**：CNV gate 6/6；模式夹具 15/15；DSH genomeflow 54/54；bash -n、git diff
--check 通过。**未运行真实 CNV 检出/验证，也未有真实病例报告。** 该门控只保证：
在已有筛查候选之后，没有正交确认的 CNV 不能被写成正式 ACMG/诊断或阴性。
真实 WES CNV 检测性能仍未建立，需以后积累带正交 CMA 的病例评估；此轮未改
`s05` 的 PHENO_PANEL 输入或任何真实病例。

---

# 十二、WES 外显子覆盖提示与 WGS Delly 封装（2026-12-22 后续）

用户确认继续实现上节的两条候选发现路径。SKILL 版本 `2.3.0-dsh` → **`2.4.0-dsh`**。
仍然没有真实病例运行，也没有把筛查结果升级为临床确认。

## 12.1 WES：按候选基因取外显子，只给未确认覆盖提示

新增 `pipeline/scripts/wes_exon_coverage_hint.py`（标准库，无新依赖）：

- `prepare`：读 ANNOVAR `hg38_refGeneWithVer.txt`，每个候选基因选 CDS 最长转录本；
  把合并外显子写 4 列 BED（`chrom start end GENE|E###`）及 metadata。
- `scan`：读每样本 `mosdepth --by <该BED>` 产出的 `.regions.bed.gz`（5 列，均值深度）；
  按样本内常染色体 exon 中位深度归一化；仅在同基因内**连续 ≥2 个**同向超阈外显子
  写 `screen_positive_unconfirmed` 候选。无父母的 Singleton 不要求父母；Trio/Quad
  用 `family_observation` 记录同向信号是否也见于母亲/父亲/第二子代（只是观察）。
- 输出：`wes_exon_metrics.tsv`、`wes_gene_summary.tsv`（显式
  `no_screen_signal_under_limitations` / `not_callable`）、`wes_hint_summary.json`
  与可直接交 `cnv_evidence_gate.py` 的 `wes_cnv_candidates.tsv`（仅未确认）。
- 限制：没有 PoN；用候选基因外显子内中位数归一化；`--screen-low 0.65`/
  `--screen-high 1.35`/`--min-exon-mean-depth 20`/`--min-exons 2` 是可覆盖的
  未校准筛查默认值，不是临床 cutoff；单外显子不够；X/Y 跳过；仅外显子均值，不给出
  覆盖 breadth/GC/mappability/假基因证明；所有候选必须正交验证。

## 12.2 WGS：Delly 2.6 实际命令封装

新增：

- `pipeline/scripts/wgs_delly_wrapper.sh`：仅 `ASSAY=WGS`；从 `all_sample_ids`
  取 `$WORKDIR/<ID>/<ID>.final.cram` 及 `.crai`，分别支持 `all|sr|cnv`。
  实际 Delly 2.6.0 的 SV 命令是 **`sr`**；旧文档的 `delly call` 在 2.6.0 报
  `Unrecognized command call`，封装已改。`sr` 用全部样本 CRAM，`cnv` **每样本**
  一次并 `-m germline`；各自经 `delly filter -f germline -p`，转 VCF.gz 并 index。
- `pipeline/scripts/delly_to_cnv_candidates.py`：用 `bcftools query` 取
  `%INFO/SVTYPE/%INFO/END/GT` 和样本列；只纳入 `FILTER=PASS` 且有 alt carrier 的行；
  `delly_sr` 与 `delly_cnv` 的常染色体 DEL/DUP 进 `wgs_delly_cnv_candidates.tsv`
  且证据恒为 `screen_positive_unconfirmed`，其余 SV（INS/INV/BND 等）只留
  `wgs_delly_sv_candidates.tsv`。基因名来自 refGene 重叠；无注释写 UNANNOTATED。
  编码或非 DEL/DUP 不进入 CNV 评分表；`cnv_id` 唯一。
- 封装自动调用 `cnv_evidence_gate.py`；`gate/` 中 confirmed 是 0（除非另补正交确认）。
  原始 BCF/VCF 和 `wgs_delly_summary.json` 保留用于审计。`DELLY_EXCLUDE_BED` 可选，
  没有时写限制；Delly 2.6 的 `cnv` 没要求外部 mappability 文件，旧版文档已纠正。
- X/Y 的 Delly CNV 默认不进入候选表（性别感知分析另行）；raw 输出仍保留。

## 12.3 测试与验收

新增：

- `test_wes_exon_coverage_hint.py`（5 项）：refGene 最长 CDS 选择、BED/metadata、
  Trio/Quad/Singleton 角色、连续双 exon DEL/DUP 仅未确认、单 exon/低覆盖不误报、
  接入 gate 后仍 confirmed=0。
- `test_wgs_delly.py`（5 项）：fake bcftools 事件表与 wrapper dry-run；验证 sr/cnv
  命令、Trio/Quad/Singleton CRAM 传参、WES 禁止、缺 CRAM 拒绝、PASS/GT/non-CNV/
  non-autosomal 过滤、基因重叠、全部未确认。

**验收**：新 10 项通过；全量流水线测试 **31 项**（模式/清单 15 + CNV gate 6 +
WES hint 5 + WGS Delly 5）；DSH genomeflow 54 项仍通过；shell/Python 语法与
git diff --check 通过。**没有真实 WES/WGS 数据运行**：Delly 真实执行、阳性率、
灵敏度/特异度、外部 mappability/exclude 资源验证仍未做。未 commit/push。

---

# 十三、仓库双入口：AGY `skill/` + DSH overlay `skill-dsh/`（2026-12-22）

用户要求 AGY 继续用原 `skill/`，DSH 的专属适配进入独立仓库目录，共享
`pipeline/`，互不覆盖，并加同步检查。已完成：

- `skill-dsh/prenatal-trio-genome-analysis/`：本机 DSH 技能完整复制（53 个文件；
  不含 `__pycache__`/`.DS_Store`）。保留 DSH 五道门控、A1/A2、双交付物、三类变异
  清单、`genomeflow` 后端、54 项测试、locks/examples、PORTING_NOTES。
- `skill/`：保持 Antigravity 工具名。只同步平台无关的临床 CNV gate / WES 提示 /
  Delly 2.6 / AlphaGenome 退出政策；根 README 明示两个入口的边界。
- `scripts/check_skill_sync.py`：
  - 检查两边 skill name、DSH `-dsh`/AGY `-agy` 版本、共享 reference 与 6 个共享
    pipeline 脚本存在、核心临床状态词存在；
  - AGY 主入口不得出现 `DSH`、`workspace-write`、`run_in_background`、
    `job_output`、`genomeflow`、`ask_user_question` 等 DSH 专用术语；
  - DSH overlay 必须保留 `genomeflow`/`ask_user_question`/`subagent` 能力标志；
  - `--installed PATH` 时忽略缓存，对 DSH 仓库 overlay 与本机安装逐文件 SHA-256
    比较；差异只报告并退出 1，不自动覆盖。
- `skill-dsh/README.md` 写安装/同步命令；根 README 增加 overlay 与检查命令。
- 新增 `pipeline/tests/test_skill_sync.py`（3 项）；流水线测试总数 **34**。

验收：`check_skill_sync.py`（repo 检查 + 本机安装 53 文件比对）通过；
3 项同步测试通过；全部 34 项通过；DSH genomeflow 54 项仍通过。
**边界**：同步检查防漂移，不验证科学结论/真实临床性能，也不会自动替用户覆盖本机
安装或提交。DSH 本机副本仍是当前会话目录的 `.dsh/skills/...`，仓库 overlay 是
共享/可复现副本。
