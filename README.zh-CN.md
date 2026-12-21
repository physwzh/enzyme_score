# enzyme-scoring

[English Documentation](README.md)

`enzyme-scoring` 是一个**轻量、调度器无感知**的酶变体多工具打分与筛选技能包：

- **LLM** 负责理解自然语言意图、生成 `plan.json`、解释结果与给出候选建议。
- **确定性脚本** 负责输入校验、各方法独立打分、结果合并、硬筛选与 Z-score 加权融合。
- 所有打分脚本均为**单次前台 CLI 命令**，可直接本地运行，也可由用户自行放入任何任务调度方式中执行。

## 1. 目录结构

```text
enzyme-scoring/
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
│   ├── validate.py              # 计划、输入表、样本规模与后端就绪检查
│   ├── merge.py                 # 合并各方法 scores_long.csv
│   └── fusion.py                # 硬筛选、Z-score 标准化与加权排名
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

推荐为所有依赖 Python 的方法创建一个统一的 conda 环境 **`enzyme_score`**：

```bash
conda create -n enzyme_score python=3.11 -y
conda activate enzyme_score
pip install numpy pandas
```

然后直接编辑 `config/model_config.json` 并填写本机路径。

`config/model_config.json` 说明：
- `default_env`：所有依赖 Python 的方法默认共用的 conda 环境名（或环境目录 / 解释器路径），默认推荐 `"enzyme_score"`。
- 下载工具后填写目录或可执行文件路径（`ligandmpnn.dir`、`esm-if1.dir`、`foldx.binary`）；`catapro-v2.dir` 可留空。
- 每个配置项后面的 `*_desc` 字段解释了该参数的含义。

> 每次运行前，`scripts/validate.py --config config/model_config.json` 会检查所需环境与路径是否存在；如有缺失，会提醒用户选择 **① 自行在 `config/model_config.json` 指定路径/环境**，或 **② 让 agent 协助安装/配置**。

## 3. 七种打分方法的下载与获取链接

| 方法 | 官方仓库 / 下载地址 | 是否需手动下载或认证 | `model_config.json` 配置项 | 注意事项 |
|---|---|---|---|---|
| **CataPro-v2** | [physwzh/CataPro-v2](https://github.com/physwzh/CataPro-v2)（初代：[zchwang/CataPro](https://github.com/zchwang/CataPro)） | `methods/catapro-v2/CataPro-v2/` 已内置推理代码和 `model0`/`fold0` 权重，完整 10 折权重可在 v2 的 Git 仓库获取；只需将 [ProtT5](https://huggingface.co/Rostlab/prot_t5_xl_uniref50) 和 [MolT5](https://huggingface.co/laituan245/molt5-base-smiles2caption) 下载至 `methods/catapro-v2/CataPro-v2/models/` | `catapro-v2.env`、可选 `catapro-v2.dir`、`device` | 必须保留完整 `inference_group_id` 进行组内推理，推理后再按 `candidate_ids` 筛选展示 |
| **ESM-2** | [facebookresearch/esm](https://github.com/facebookresearch/esm) | 安装 `fair-esm` 即可；默认权重 `esm2_t33_650M_UR50D` 首次运行时自动下载到 PyTorch 缓存（离线环境需预先缓存） | `esm.env`、`device` | 本技能使用完整序列平均负对数概率（`esm2_nll`，越低越好） |
| **LigandMPNN** | [dauparas/LigandMPNN](https://github.com/dauparas/LigandMPNN) | **是**。需下载仓库与模型权重 | `ligandmpnn.env`、`ligandmpnn.dir` | 使用内置适配脚本；按下方说明下载权重 |
| **FoldX** | 学术许可与下载：[academic-license-info](https://foldxsuite.crg.eu/academic-license-info) · 许可条款：[licensing-and-services](https://foldxsuite.crg.eu/licensing-and-services) · [FAQ](https://foldxsuite.crg.eu/faq-page) | **是（需邮箱注册与学术许可认证）**。注册通过后按邮件指引下载可执行文件 | `foldx.binary` | `rotabase.txt` 默认在 `binary` 同目录下查找；复现模式默认 `number_of_runs=3` |
| **Pythia** | [Wublab/Pythia](https://github.com/Wublab/Pythia) | **是**。安装依赖并准备仓库、包或可执行文件 | `pythia.env`、可选 `pythia.dir` 或 `pythia.binary`、`device` | `binary` 留空时会尝试从 `env` 中调用；多点突变按单点分数求和，缺任一项则标记缺失 |
| **PSSM** | 转换工具已包含在 `methods/pssm/tools/` | 否 | `pssm.msa_source`、`pssm.colabfold_api_url` | 输出 `PSSM(mut) − PSSM(WT)`（越高越好） |
| **ESM-IF1** | [facebookresearch/esm (inverse_folding)](https://github.com/facebookresearch/esm/tree/main/examples/inverse_folding) | 安装逆折叠依赖即可；默认权重 `esm_if1_gvp4_t16_142M_UR50` 首次运行时自动下载（离线环境需预先缓存） | `esm-if1.env`、`esm-if1.dir`、`device` | 需要 `protein_pdb` 或 `complex_pdb` 及 `chain_id`；输出 `LL(mut) − LL(WT)`（越高越好） |

PSSM 默认使用 ColabFold MMseqs2 在线 API 根据野生型参考序列获取 `.a3m`。也可在 `targets.csv` 中通过 `msa_path` 提供自己的 `.a3m`，或通过 `pssm_path` 提供预计算矩阵。转换工具已包含在 `methods/pssm/tools/`。

## 4. 使用流程

克隆 LigandMPNN 后，在仓库目录运行 `bash get_model_params.sh ./model_params` 下载权重。适配脚本已内置于 `methods/ligandmpnn/fitness_ligandmpnn.py`。

Pythia 仓库已包含 `pythia/pythia-c.pt` 和 `pythia/pythia-p.pt`。可通过 pip 安装该包及依赖，或将 `pythia.dir` 指向克隆的仓库并使用已安装依赖的环境。

### 方式 A：通过支持 Skill 的 AI 调用
直接把 `enzyme-scoring/` 放在 AI 可发现的技能目录中，用自然语言描述目标（例如：“用 BglB 的结构和候选表，按 `kcat` 筛选并加重稳定性权重”）。AI 会按 `SKILL.md` 自动完成计划生成、校验、调用与解读。

### 方式 B：命令行直接运行

1. **前置校验（输入表、样本规模与后端配置）**
   ```bash
   python3 scripts/validate.py --plan plan.json --config config/model_config.json --out run/validation.json
   ```
2. **运行选中的打分方法**（每个方法写独立目录，支持 `--dry-run` 预演）
   ```bash
   python3 methods/catapro-v2/score.py --plan plan.json --config config/model_config.json --out-dir run/catapro-v2
   python3 methods/esm/score.py        --plan plan.json --config config/model_config.json --out-dir run/esm
   python3 methods/ligandmpnn/score.py --plan plan.json --config config/model_config.json --out-dir run/ligandmpnn
   python3 methods/foldx/score.py      --plan plan.json --config config/model_config.json --out-dir run/foldx
   python3 methods/pythia/score.py     --plan plan.json --config config/model_config.json --out-dir run/pythia
   python3 methods/pssm/score.py       --plan plan.json --config config/model_config.json --out-dir run/pssm
   python3 methods/esm-if1/score.py    --plan plan.json --config config/model_config.json --out-dir run/esm-if1
   ```
3. **合并结果**
   ```bash
   python3 scripts/merge.py --plan plan.json --scores-dir run --out-dir run/merged
   ```
4. **硬筛选、Z-score 标准化与加权排名**
   ```bash
   python3 scripts/fusion.py --plan plan.json --scores run/merged/scores_long.csv --out-dir run/fusion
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

## 准备 CataPro-v2 输入

首先准备 CataPro-v2 CSV，每个酶与底物组合都必须包含 `WT`/`wt` 行，可选提供 `.cif` 或 `.pdb` 结构。运行 `python scripts/prepare_inputs.py --input input.csv --out-dir prepared`，然后依次运行 `validate.py`、`score.py`、`merge.py` 和 `fusion.py`。准备报告会检查结构序列是否与 CSV 中的 WT 一致。结构缺失或不完整时，建议使用 AlphaFold3、Boltz-2、OpenDDE 或 Protenix 预测完整的酶 + 底物复合物结构；`--strict-structure` 会在结构缺失或不匹配时返回错误。
