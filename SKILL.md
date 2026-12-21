---
name: enzyme-scoring
description: Plan, validate, merge, and rank enzyme variant scores.
---
# Enzyme scoring / 酶变体评分

LLM 负责识别意图、生成 `plan.json`、解释结果；脚本负责确定性校验、合并和融合。Use `schemas/plan.schema.json` as the plan contract, `schemas/inputs.md` and `schemas/outputs.md` for tables, and `config/model_config.json` for backend configuration.

## 标准交互流程（5 阶段 SOP）

### 阶段 1：启动与工具自检（Agent 主动执行，严格限定范围）

1. **仅读取**本 `SKILL.md` 与 `config/model_config.json`。
2. **只检查 `config/model_config.json` 中记录的项及内置默认目录是否存在**：
   - 运行环境（`default_env` / 各方法 `env`，默认推荐 conda 环境 **`enzyme_score`**）是否存在。
   - 记录的目录/文件是否存在（`catapro-v2` 检查内置 `methods/catapro-v2/CataPro-v2/models/` 下的 `prot_t5_xl_uniref50` 与 `molt5-base-smiles2caption`；`ligandmpnn.dir`、`foldx.binary`、`pythia.binary`/`env`、`esm-if1.dir`、`pssm` 默认 `colabfold_api`）。
   - **严禁全盘或跨目录搜索**（不要用 `find`、`locate` 或猜测其他路径去翻找用户机器上已有软件/权重）。
3. **汇报自检结果**：若全部存在则进入阶段 2；只要有任何记录为空或路径不存在，**立即停止排查并提醒用户**，给出两个选项：**（1）由用户直接提供/填写已有文件路径或 conda 环境**，或**（2）让 agent 在本机安装/下载到指定位置**。
   - **回写配置（必须执行）**：无论是用户提供了已有路径，还是由 agent 下载完模型并安装好环境，完成后都必须**立即更新 `config/model_config.json`**，把刚准备好的环境名（`default_env` / 各方法 `env`）、工具目录（`dir`）或可执行文件（`binary`）写入其中，确保后续自检和重跑可直接复用。
   > 如果单个 `enzyme_score` 环境出现依赖冲突（例如 `torch-geometric` 与 `transformers`），可在 `config/model_config.json` 中为各方法指定独立的 conda 环境。

### 阶段 2：向用户确认需求（一次问清 3 件事）
1. **主要想优化酶的哪类性能？**（向用户简要介绍各模型适用场景）
   - **均衡类**：`esm`（ESM-2）、`esm-if1`、`ligandmpnn`、`pssm`（反映进化保守性与序列/结构适配度）。
   - **酶动力学类**：`catapro-v2`（直接预测 `kcat`、`Km`、`kcat/Km`）、`esm`（虽无显式动力学属性，但已有研究表明其打分与酶活性存在相关性）。
   - **热稳定性类**：`foldx`、`pythia`。
   - **默认 Z-score 权重预设**（可在 `config/profiles/` 查看，`fusion.py` 会按实际选中模型自动归一化）：

   | 优化目标 | Profile | `catapro-v2` | `esm` | `esm-if1` | `ligandmpnn` | `pssm` | `foldx` | `pythia` |
   |---|---|---|---|---|---|---|---|---|
   | **综合能力**（默认） | `target-default` | 1/7 | 1/7 | 1/7 | 1/7 | 1/7 | 1/7 | 1/7 |
   | **偏向酶活性** | `target-activity` | **0.25** | **0.17** | 0.12 | 0.12 | 0.12 | **0.11** | **0.11** |
   | **偏向热稳定性** | `target-stability` | **0.08** | **0.08** | 0.12 | 0.12 | 0.12 | **0.24** | **0.24** |

   > 若稳定性是硬性要求，可在 `plan.json` 叠加 `filters` 先过滤再排序；若优化目标为降低 `Km`，`catapro-v2` 的 `log10_km` 方向设为 `-1`。
2. **选用哪些模型？**：默认**全部 7 个执行**，也可由用户指定子集。
3. **输入文件与突变规模**：
   - 必需：**CataPro-v2 格式 CSV**（`Enzyme_id, type, sequence, smiles`，且**每组必须包含 `WT`/`wt` 行**）。
   - 若包含结构依赖方法（`ligandmpnn`/`foldx`/`pythia`/`esm-if1`）：提供 `.cif` 或 `.pdb`（推荐 **酶+底物复合物结构**）。
   - 若包含 `pssm`：默认走 ColabFold API 自动获取 `.a3m`，也可提供自己的 `.a3m` / `.pssm`。

### 阶段 3：输入转换与预检
1. 运行 `python3 scripts/prepare_inputs.py --input input.csv --out-dir prepared [--structure complex.cif] [--chain-id A] [--methods ...]`：
   - 校验每组 `WT` 行并自动推导突变名；若为 `.cif` 自动转为 `.pdb`。
   - 检查结构链序列是否与 CSV 的 WT 一致、是否含非水配体。若残基缺失/不一致，提醒更换结构并推荐用 **AlphaFold3、Boltz-2、OpenDDE 或 Protenix** 预测完整的**酶+底物复合物结构**（`--strict-structure` 可将其设为致命错误）。
2. 运行 `python3 scripts/validate.py --plan prepared/plan.json --config config/model_config.json --out run/validation.json`。
3. **执行环境与调度方式确认（必须向用户确认）**：
   - 在下一步即将运行打分任务前，主动检测本机是否安装了作业调度系统以及是否有可用 GPU（`command -v nvidia-smi && nvidia-smi -L`）。
   - 向用户汇报检测结果，并**明确询问要在哪执行预测任务**：本机 CPU / 本机 GPU，还是提交到指定队列/节点（例如用户偏好的分区与排除节点）。
4. 简短复述本次计划（目标、权重、选中模型、样本规模警告、执行位置与设备），**经用户确认后再开跑**。

### 阶段 4：执行打分、合并与融合
依次运行（各方法可按需单独执行）：
```bash
python3 methods/<id>/score.py --plan prepared/plan.json --config config/model_config.json --out-dir run/<id>
python3 scripts/merge.py --plan prepared/plan.json --scores-dir run --out-dir run/merged
python3 scripts/fusion.py --plan prepared/plan.json --scores run/merged/scores_long.csv --out-dir run/fusion
```
> **执行效率原则**：直接按命令执行各 `methods/<id>/score.py`，**不要在未报错前逐个阅读脚本源码**；只有某个方法实际报错时再去排查对应代码和 `methods/<id>/SKILL.md`。

### 阶段 5：结果解读与迭代追问
- 报告 Top 候选、原始分、Z-score 贡献与冲突指标（如 `kcat` 高但 `foldx` 不利）。
- **缺分或被硬筛选过滤的候选单独列出原因，不混入正式排名**。
- 4 种意图：`score`（全流程打分）、`add_scores`（补跑方法；`catapro-v2` 仍须保留完整 `inference_group_id`）、`rerank`（仅改权重/方向/筛选重排）、`explain`（直接解读现有结果）。

## 中断恢复与进度续跑

当任务因安装环境/工具、排查报错或会话中断而未一口气完成，且用户表达 **“继续执行酶的多指标打分”** 等类似意图时，Agent 必须按以下步骤回到主线：
1. **检查现有产物与状态**：查看当前工作目录下已生成的 `prepared/`（`plan.json`、`targets.csv`、`variants.csv`、`prepare_report.json`）、`run/validation.json`、各方法目录 `run/<id>/{scores_long.csv,run_meta.json}`、`run/merged/` 与 `run/fusion/`。
2. **向用户汇报当前进度**：清晰列出 **已完成** 的步骤/方法（含有效条数或缺失情况）以及 **未完成** 的步骤/方法（含阻塞原因，如环境未就绪或尚未执行）。
3. **从断点继续**：跳过已完整完成的步骤与方法（如 `scores_long.csv` 已存在且非 `--dry-run` 产物），仅补齐缺失环节并继续执行 `merge.py` → `fusion.py` → 结果解读。

## 样本规模与适用性提示

- **规划建议**：优先引导用户一次评估多个设计位点/突变，推荐围绕目标位点做饱和突变（`选定位点 × 19` 种氨基酸）。若仅使用 PSSM、Pythia、LigandMPNN（缓存结构后）等轻量/全扫描方法，可直接默认全长饱和突变；若包含 FoldX 等耗时结构方法，应先提示计算规模，建议先确认目标位点或用轻量方法初筛。
- **`n == 1`（如仅预测野生型 WT）**：跳过 Z-score 融合排名，不将 `composite_score = 0.0` 解读为有效排名。仅 `catapro-v2`（绝对动力学估计，但无组内中心化增益）和 `esm`（完整序列平均负对数概率绝对值）具有独立数值意义；其余 5 种方法（`pssm`、`esm-if1`、`pythia`、`foldx`、`ligandmpnn`）主要度量相对 WT 的突变变化，不用于单条 WT 排序。
- **`2 <= n < 5`（小样本）**：保留计算但必须显式提示——此时 Z-score 方差估计不稳定、对极值敏感，且 `catapro-v2` 组内中心化信号偏弱，建议补充对照变体或扩大突变集。
- **`n >= 5`**：正常执行 Z-score 标准化与综合排名。

In reproduce mode use the benchmark profile (`benchmark-bglb`) and preserve its locked settings. In target mode choose endpoint directions and weights explicitly. Paths in the plan and table fields are relative to the plan directory.
