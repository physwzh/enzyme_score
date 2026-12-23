# Enzyme_mutant_scoring

[English Documentation](README.md)

`Enzyme_mutant_scoring` 是一个**轻量、调度器无感知**的酶变体多工具打分与筛选技能包：

- **LLM** 负责理解自然语言意图、生成 `plan.json`、解释结果与给出候选建议。
- **确定性脚本** 负责输入校验、各方法独立打分、结果合并、硬筛选与 Z-score 加权融合。
- 所有打分脚本均为**单次前台 CLI 命令**，可直接本地运行，也可由用户自行放入任何任务调度方式中执行。

## 1. 目录结构

```text
Enzyme_mutant_scoring/
├── SKILL.md                     # 总技能说明（给 LLM 阅读）
├── README.md                    # 英文说明文档
├── README.zh-CN.md              # 中文说明文档（本文件）
├── config/
│   ├── model_config.json    # 环境与工具目录配置模板（带参数说明）
│   └── profiles/
│       ├── benchmark-bglb.json  # BglB 七方法等权复现配置
│       └── target-default.json  # 目标模式默认配置
├── schemas/
│   ├── plan.schema.json         # plan.json 结构定义
│   ├── inputs.md                # 输入表字段说明
│   └── outputs.md               # 输出表字段说明
├── common/                      # 公共 IO / 规划 / 环境解析工具
├── scripts/
│   ├── generate_saturation.py   # 全长/目标位点单点饱和突变生成
│   ├── prescreen.py             # 预筛选并构建缩减后的正式评分计划
│   ├── validate.py              # 计划、输入表、样本规模与后端就绪检查
│   ├── merge.py                 # 合并各方法 scores_long.csv
│   └── fusion.py                # 硬筛选、Z-score 标准化与加权排名
├── examples/
│   ├── bglb_muts.csv            # CataPro-v2 格式示例输入表
│   └── bglb_complex.pdb         # 酶-底物复合物示例结构
├── methods/                     # 7 个方法的子技能（SKILL.md + score.py）
│   ├── catapro-v2/
│   ├── esm/
│   ├── ligandmpnn/
│   ├── foldx/
│   ├── pythia/
│   ├── pssm/
│   └── esm-if1/
└── tests/                       # 单元测试
```

## 2. 环境准备与 `config/model_config.json`

有两种途径准备环境和工具：

1. **通过 Agent 对话完成**。启动支持 Skill 的 Agent，发送[使用流程中的首条提示词](#方式-a通过支持-skill-的-ai-调用)。Agent 会先检查配置中的环境、工具和模型权重。缺少依赖时，可以通过对话向 Agent 提供已有路径，或请 Agent 安装和部署；Agent 会将相应配置写入 `config/model_config.json`。
2. **自行安装和配置**。按下方的方法表安装所选工具、下载所需权重并准备运行环境，再将环境名、工具目录或可执行文件路径填入 `config/model_config.json`。

自行安装时，可选择统一环境或按方法分别配置环境。以下命令在仓库根目录执行。

### 方案一：统一环境

创建环境并安装本项目依赖：

```bash
conda create -n enzyme_score python=3.11 -y
conda activate enzyme_score
python -m pip install -r requirements.txt
```

按照 `requirements.txt` 中的说明安装与 PyTorch 及计算设备匹配的 `torch-scatter`。然后按下一节获取所选工具和权重，并安装各工具自身的依赖。

编辑 `config/model_config.json`，将 `default_env` 设置为环境名或环境绝对路径，并将各方法的 `env` 留空以使用该环境：

```json
{
  "default_env": "/path/to/conda/envs/enzyme_score",
  "backends": {
    "esm": {"env": ""},
    "catapro-v2": {"env": ""}
  }
}
```

### 方案二：各方法使用独立环境

先创建一个运行公共脚本的环境，再为需要隔离依赖的方法创建环境。以下以 ESM 和 CataPro-v2 为例：

```bash
conda create -n enzyme_score python=3.11 -y
conda activate enzyme_score
python -m pip install numpy pandas biopython

conda create -n enzyme_esm python=3.11 -y
conda activate enzyme_esm
python -m pip install numpy pandas torch fair-esm

conda create -n enzyme_catapro python=3.11 -y
conda activate enzyme_catapro
python -m pip install -r requirements.txt
```

按照 `requirements.txt` 的说明为 CataPro-v2 安装匹配的 `torch-scatter`，并按下一节准备权重。其他选用的方法可同样创建独立环境，在各环境内安装该方法的依赖，并根据下一节配置工具和权重。FoldX 通过 `foldx.binary` 指定可执行文件，PSSM 使用运行评分脚本的 Python 环境。

在配置文件中分别填写环境路径，例如：

```json
{
  "default_env": "/path/to/conda/envs/enzyme_score",
  "backends": {
    "esm": {"env": "/path/to/conda/envs/enzyme_esm"},
    "catapro-v2": {"env": "/path/to/conda/envs/enzyme_catapro"}
  }
}
```

以上 JSON 是需要修改的字段示例，请保留原配置文件中的其他方法和字段。方法的 `env` 留空时使用 `default_env`；也可填写可识别的 conda 环境名或 Python 解释器路径。运行 `prepare_inputs.py`、`validate.py`、`merge.py`、`fusion.py` 及 PSSM 时，先激活公共环境。各外部工具的目录或可执行文件仍需按下一节填写，配置项的 `*_desc` 字段提供了说明。

> 每次运行前，`scripts/validate.py --config config/model_config.json` 会检查所需环境与路径是否存在；如有缺失，会提醒用户选择 **① 自行在 `config/model_config.json` 指定路径/环境**，或 **② 让 agent 协助安装/配置**。

## 3. 七种打分方法的下载与获取链接

| 方法 | 官方仓库 / 下载地址 | 是否需手动下载或认证 | `model_config.json` 配置项 | 注意事项 | 所需输入 |
|---|---|---|---|---|---|
| **CataPro-v2** | [physwzh/CataPro-v2](https://github.com/physwzh/CataPro-v2)（初代：[zchwang/CataPro](https://github.com/zchwang/CataPro)） | `methods/catapro-v2/CataPro-v2/` 已内置推理代码和 `model0`/`fold0` 权重，完整 10 折权重可在 v2 的 Git 仓库获取；只需将 [ProtT5](https://huggingface.co/Rostlab/prot_t5_xl_uniref50) 和 [MolT5](https://huggingface.co/laituan245/molt5-base-smiles2caption) 下载至 `methods/catapro-v2/CataPro-v2/models/` | `catapro-v2.env`、可选 `catapro-v2.dir`、`device` | 必须保留完整 `inference_group_id` 进行组内推理，推理后再按 `candidate_ids` 筛选展示 | 变体序列、底物 SMILES，以及完整推理组 |
| **ESM-2** | [facebookresearch/esm](https://github.com/facebookresearch/esm) | 安装 `fair-esm` 即可；默认权重 `esm2_t33_650M_UR50D` 首次运行时自动下载到 PyTorch 缓存（离线环境需预先缓存） | `esm.env`、`device` | 本技能使用完整序列平均负对数概率（`esm2_nll`，越低越好） | 变体序列 |
| **LigandMPNN** | [dauparas/LigandMPNN](https://github.com/dauparas/LigandMPNN) | **是**。需下载仓库与模型权重 | `ligandmpnn.env`、`ligandmpnn.dir` | 使用内置适配脚本；按下方说明下载权重 | 变体序列、含非水配体的复合物结构、链 ID、突变定义 |
| **FoldX** | 学术许可与下载：[academic-license-info](https://foldxsuite.crg.eu/academic-license-info) · 许可条款：[licensing-and-services](https://foldxsuite.crg.eu/licensing-and-services) · [FAQ](https://foldxsuite.crg.eu/faq-page) | **是（需邮箱注册与学术许可认证）**。注册通过后按邮件指引下载可执行文件 | `foldx.binary` | `rotabase.txt` 默认在 `binary` 同目录下查找；复现模式默认 `number_of_runs=3` | 参考结构、链 ID、突变定义 |
| **Pythia** | [Wublab/Pythia](https://github.com/Wublab/Pythia) | **是**。安装依赖并准备仓库、包或可执行文件 | `pythia.env`、可选 `pythia.dir` 或 `pythia.binary`、`device` | `binary` 留空时会尝试从 `env` 中调用；多点突变按单点分数求和，缺任一项则标记缺失 | 参考结构、突变定义 |
| **PSSM** | 转换工具已包含在 `methods/pssm/tools/` | 否 | `pssm.msa_source`、`pssm.colabfold_api_url` | 输出 `PSSM(mut) − PSSM(WT)`（越高越好） | 突变定义，以及预计算 PSSM、MSA 或用于在线生成 MSA 的参考序列 |
| **ESM-IF1** | [facebookresearch/esm (inverse_folding)](https://github.com/facebookresearch/esm/tree/main/examples/inverse_folding) | 安装逆折叠依赖即可；默认权重 `esm_if1_gvp4_t16_142M_UR50` 首次运行时自动下载（离线环境需预先缓存） | `esm-if1.env`、`esm-if1.dir`、`device` | 需要 `protein_pdb` 或 `complex_pdb` 及 `chain_id`；输出 `LL(mut) − LL(WT)`（越高越好） | 变体序列、参考结构、链 ID |

PSSM 默认使用 ColabFold MMseqs2 在线 API 根据野生型参考序列获取 `.a3m`。也可在 `targets.csv` 中通过 `msa_path` 提供自己的 `.a3m`，或通过 `pssm_path` 提供预计算矩阵。转换工具已包含在 `methods/pssm/tools/`。

## 4. 使用流程

克隆 LigandMPNN 后，在仓库目录运行 `bash get_model_params.sh ./model_params` 下载权重。适配脚本已内置于 `methods/ligandmpnn/fitness_ligandmpnn.py`。

Pythia 仓库已包含 `pythia/pythia-c.pt` 和 `pythia/pythia-p.pt`。可通过 pip 安装该包及依赖，或将 `pythia.dir` 指向克隆的仓库并使用已安装依赖的环境。

### 输入格式与准备

准备 UTF-8 编码的 CataPro-v2 格式 CSV，包含以下非空列：

| 列名 | 含义 |
|---|---|
| `Enzyme_id` | 酶的标识；同一酶与底物的行使用相同标识 |
| `type` | 变体名称；若包含野生型，使用 `WT` 或 `wt` 标识 |
| `sequence` | 完整蛋白质氨基酸序列 |
| `smiles` | 底物的 SMILES 字符串 |

例如（序列仅用于说明格式）：

```csv
Enzyme_id,type,sequence,smiles
enzyme1,WT,MAKLV,CCO
enzyme1,K3A,MAALV,CCO
```

输入要求：

- **分组与野生型**：按 `Enzyme_id` 和 `smiles` 分组。当前输入准备脚本要求每组包含野生型行，`type` 填写 `WT` 或 `wt`；同组多行野生型的序列必须一致。缺少野生型时，脚本无法推导突变并会停止。
- **突变定义**：脚本通过变体与野生型序列的差异生成突变名，例如 `K3A` 表示参考序列第 3 位由 K 变为 A。长度不同的序列会产生警告，无法自动推导替换突变。
- **结构参考**：使用结构方法时，请提供与突变参考序列一致的 PDB 或 mmCIF 结构，建议使用野生型酶与底物的复合物。突变位点的原始氨基酸、链及残基编号必须与结构对应；不一致可能导致 FoldX 失败或 Pythia 缺分。
- **可选输入**：CSV 可包含 `structure_path`、`chain_id`、`msa_path` 和 `pssm_path`；相对路径以 CSV 所在目录为基准。PSSM 可使用提供的 MSA、预计算矩阵或默认在线 MSA 服务。

运行以下命令生成 `plan.json`、目标和变体表及准备报告：

```bash
python3 scripts/prepare_inputs.py --input input.csv --out-dir prepared --structure complex.cif --chain-id A
```

`--structure` 和 `--chain-id` 可按实际情况省略；`--structure` 仅适用于单个酶和底物组，多组时可在 CSV 的 `structure_path` 和 `chain_id` 列分别指定。准备报告检查结构链序列与 WT 的一致性及配体情况；`--strict-structure` 可将缺失或不匹配视为错误。详细表结构见 [输入规范](schemas/inputs.md)。

### 方式 A：通过支持 Skill 的 AI 调用

给 Agent 的第一条提示词：

> 请使用位于 `/home/wangzhihao/apps/enzyme_score` 的 `Enzyme_mutant_scoring` 技能，为我们的项目执行多指标酶变体打分。请严格按照该技能的 `SKILL.md` 流程推进，并告诉我你的自检结果以及开始前需要我提供什么。

### 方式 B：命令行直接运行

1. **前置校验（输入表、样本规模与后端配置）**
   ```bash
   python3 scripts/validate.py --plan prepared/plan.json --config config/model_config.json --out run/validation.json
   ```
2. **运行选中的打分方法**（每个方法写独立目录，支持 `--dry-run` 预演）
   ```bash
   python3 methods/catapro-v2/score.py --plan prepared/plan.json --config config/model_config.json --out-dir run/catapro-v2
   python3 methods/esm/score.py        --plan prepared/plan.json --config config/model_config.json --out-dir run/esm
   python3 methods/ligandmpnn/score.py --plan prepared/plan.json --config config/model_config.json --out-dir run/ligandmpnn
   python3 methods/foldx/score.py      --plan prepared/plan.json --config config/model_config.json --out-dir run/foldx
   python3 methods/pythia/score.py     --plan prepared/plan.json --config config/model_config.json --out-dir run/pythia
   python3 methods/pssm/score.py       --plan prepared/plan.json --config config/model_config.json --out-dir run/pssm
   python3 methods/esm-if1/score.py    --plan prepared/plan.json --config config/model_config.json --out-dir run/esm-if1
   ```
3. **合并结果**
   ```bash
   python3 scripts/merge.py --plan prepared/plan.json --scores-dir run --out-dir run/merged
   ```
4. **硬筛选、Z-score 标准化与加权排名**
   ```bash
   python3 scripts/fusion.py --plan prepared/plan.json --scores run/merged/scores_long.csv --out-dir run/fusion
   ```

融合公式为组内方向统一后的 Z-score 加权平均（默认 `ddof=0`、`complete_case` 共同有效样本）：
- **复现模式**（如 `benchmark-bglb`）：七方法等权，方向固定为 `CataPro+、ESM−、LigandMPNN−、FoldX−、Pythia−、PSSM+、ESM-IF1+`。
- **目标模式**：由 `plan.json` 指定目标预测头、方向、非负权重与硬筛选条件 `filters`。

## 5. 样本规模提示

- **推荐多选设计位点与突变**（例如选定位点 × 19 种氨基酸的饱和突变）。PSSM、Pythia、LigandMPNN 等轻量全扫描方法可直接默认全长饱和；包含 FoldX 等重计算方法时，建议先确认目标位点以控制耗时。
- **`n == 1`（如仅预测野生型 WT）**：跳过 Z-score 融合排名；仅 `catapro-v2`（绝对动力学估计，无组内中心化增益）与 `esm`（绝对序列平均负对数概率）有独立数值意义，其余 5 种方法主要度量相对 WT 变化。
- **`2 <= n < 5`**：会给出警告，提示 Z-score 方差不稳定且 `catapro-v2` 组内中心化信号偏弱。

## 6. 运行单元测试

```bash
python3 -m unittest discover -s tests -v
```

## Notes

- **自然语言驱动**：使用内置 Skill 描述优化目标，AI 可协助选择方法、制定计划、检查输入和配置、执行评分并解释结果。
- **安装与现有工具配置**：仓库提供各方法的获取途径、配置说明和使用要求。用户可以通过自然语言让 AI 协助安装和配置，也可以将已部署工具的路径和环境填入配置文件。
- **清晰的执行指引**：内置 Skill 预先定义任务目标、操作步骤、输入输出和异常处理，帮助 Agent 减少重复规划和信息检索，节省执行过程中的 token 消耗。
- **可扩展的评分流程**：各方法独立执行并采用统一的结果格式，可根据需要接入其他打分工具。新增方法需要实现相应适配并更新方法注册、校验等相关代码，并非仅修改配置即可接入。
- **灵活筛选与重排**：可选择方法、调整评分方向和权重、设置硬筛选条件，也可基于已有结果补跑方法或重新排名。
- **结果可追溯，支持续跑**：保留原始分数、缺失原因和各方法对综合分数的贡献；Skill 可检查现有产物并从未完成的环节继续。

可使用 `scripts/generate_saturation.py` 预览并生成全长单点饱和突变，再使用 `scripts/prescreen.py` 在高成本评分前筛选，生成仅包含野生型和通过筛选变体的正式评分计划。预筛选和正式评分应使用独立目录，避免合并时混入不同阶段的分数。

```text
scripts/
  generate_saturation.py
  prescreen.py
```

```bash
python scripts/generate_saturation.py --input input.csv --output run/saturation.csv --report run/scale.json
python scripts/prescreen.py --plan run/prepared/plan.json --scores run/prescreen/scores_long.csv --rule 'pythia:pythia_score<=5' --out-dir run/formal_inputs
# Run formal scoring from run/formal_inputs/plan.json into run/formal/.
```
