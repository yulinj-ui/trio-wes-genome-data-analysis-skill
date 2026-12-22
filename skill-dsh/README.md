# DSH 专属适配层（overlay）

本目录保存 **DeepSeek Harness (DSH)** 版本的
`prenatal-trio-genome-analysis` 技能。它与仓库根 `skill/` 的 **Antigravity 入口**
分开存放，互不覆盖。

| 路径 | 用途 |
|---|---|
| `skill/prenatal-trio-genome-analysis/` | Antigravity / AGY 入口，保留 `invoke_subagent`、`ask_question` 等 Antigravity 工具名 |
| `skill-dsh/prenatal-trio-genome-analysis/` | DSH 完整适配版：`ask_user_question`、`subagent`、五道硬门控、双交付物、`genomeflow` 确定性后端及其测试/锁/示例 |
| `pipeline/` | AGY 与 DSH 共享的纯 bash/Python 流水线脚本和 34 项测试 |
| `scripts/check_skill_sync.py` | 同步检查/防漂移脚本，见下 |

## DSH 安装方式

将 DSH overlay 放到 DSH 工作区的 `.dsh/skills/` 下（目录名必须保持
`prenatal-trio-genome-analysis`）：

```bash
cp -R skill-dsh/prenatal-trio-genome-analysis \
  /path/to/workspace/.dsh/skills/
```

DSH 的 `SKILL.md` 仍通过 `$TRIO_PIPELINE_DIR` 或本机默认路径调用共享 `pipeline/`，
**不要把 `pipeline/scripts/` 复制进技能目录**。`genomeflow` 是 DSH overlay 自己的
可选确定性后端（原 2.0.1-dev 包），不属于 AGY 主入口。

## 同步检查

在仓库根运行：

```bash
python3 scripts/check_skill_sync.py
python3 scripts/check_skill_sync.py --installed \
  /Users/<you>/workspace/.dsh/skills/prenatal-trio-genome-analysis
```

第一项检查：

- `skill/` 与 `skill-dsh/` 的 skill name 正确、DSH 版本带 `-dsh`、
  AGY 插件版本带 `-agy`；
- 两边共享的同名 reference 文件存在，并都引用共享流水线脚本
  `cnv_evidence_gate.py`、`wes_exon_coverage_hint.py`、`wgs_delly_wrapper.sh`；
- 两边主 `SKILL.md` 都包含核心临床 CNV 状态词；
- AGY 入口不能混入 DSH 专用术语（`DSH`、`genomeflow`、`workspace-write` 等），
  DSH overlay 保留 `genomeflow`、`ask_user_question`、`subagent`；
- `skill/plugin.json` 可解析且为 `-agy` 版本。

加 `--installed PATH` 时再逐个文件比较 SHA-256（忽略 `__pycache__`/`.pyc`/`.DS_Store`）。
如果本机安装的 DSH 副本与 `skill-dsh/` 不一致，脚本会列出缺失/多余/内容不同文件并以
非零状态退出；**不是自动覆盖**，便于先审查差异再同步。若只改了仓库 overlay，可复制
回本机 DSH 安装目录再重跑检查。

## 版本关系

- AGY 入口：`skill/plugin.json` → `2.1.0-agy`。
- DSH 入口：`skill-dsh/prenatal-trio-genome-analysis/SKILL.md` metadata → `2.4.0-dsh`。
- 共享流水线（无宿主工具依赖）：`pipeline/`；所有 34 项测试在仓库根运行：

  ```bash
  python3 -m unittest discover -s pipeline/tests -v
  ```

DSH overlay 的 `PORTING_NOTES.md` 记录 2.0→2.4 的全部适配/验收。此目录包含
机器特定快照（locks/examples），只作本机复现和审计资料，不作为跨平台安装依赖。
