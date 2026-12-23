# Enzyme_mutant_scoring

[Chinese documentation](README.zh-CN.md)

`Enzyme_mutant_scoring` is a **lightweight, scheduler-agnostic** skill package for multi-tool enzyme variant scoring and ranking:

- **LLM** handles intent recognition, `plan.json` generation, result interpretation, and candidate recommendations.
- **Deterministic scripts** handle validation, per-method scoring, merging, hard filtering, and Z-score weighted fusion.
- Every scoring script is a **single foreground CLI command** that can be run locally or wrapped by whatever execution manager the user prefers.

## 1. Directory Structure

```text
Enzyme_mutant_scoring/
├── SKILL.md                     # Top-level skill instructions (for LLM)
├── README.md                    # English documentation (this file)
├── README.zh-CN.md              # Chinese documentation
├── config/
│   ├── model_config.json    # Environment & tool directory template (with descriptions)
│   └── profiles/
│       ├── benchmark-bglb.json  # Locked 7-method equal-weight BglB reproduce profile
│       └── target-default.json  # Default target-mode profile
├── schemas/
│   ├── plan.schema.json         # plan.json schema
│   ├── inputs.md                # Input table schema
│   └── outputs.md               # Output table schema
├── common/                      # Shared IO, planning, and environment helpers
├── scripts/
│   ├── generate_saturation.py   # Full-length/targeted single-point saturation generator
│   ├── prescreen.py             # Pre-scoring filter and shrunk formal plan builder
│   ├── validate.py              # Plan, table, sample-size, and backend readiness checks
│   ├── merge.py                 # Merge per-method scores_long.csv outputs
│   └── fusion.py                # Hard filters, Z-score standardization, and weighted ranking
├── examples/
│   ├── bglb_muts.csv            # Example CataPro-v2 format input table
│   └── bglb_complex.pdb         # Example enzyme + substrate complex structure
├── methods/                     # 7 scoring method sub-skills (SKILL.md + score.py)
│   ├── catapro-v2/
│   ├── esm/
│   ├── ligandmpnn/
│   ├── foldx/
│   ├── pythia/
│   ├── pssm/
│   └── esm-if1/
└── tests/                       # Unit tests
```

## 2. Setup & `config/model_config.json`

There are two ways to set up the environment and scoring tools.

1. **Set up through an agent.** Start a skill-enabled agent and send the [first prompt in the usage section](#option-a-use-via-a-skill-enabled-llm). The agent checks the configured environments, tools, and model weights. If anything is missing, provide existing paths to the agent or ask it to install and set up the dependencies. The agent will write the corresponding settings to `config/model_config.json`.
2. **Install and configure the tools manually.** Use the method table below to install your selected tools, download the required weights, and set up their runtime environments. Enter the environment names, tool directories, or executable paths in `config/model_config.json`.

For manual setup, choose a shared environment or separate environments for individual methods. Run the commands below from the repository root.

### Option 1: Shared environment

Create the environment and install the project dependencies:

```bash
conda create -n enzyme_score python=3.11 -y
conda activate enzyme_score
python -m pip install -r requirements.txt
```

Follow the instructions in `requirements.txt` to install `torch-scatter` matching your PyTorch installation and device. Then obtain the selected tools and weights as described in the next section, and install their own dependencies.

Set `default_env` in `config/model_config.json` to the environment name or absolute path, and leave each method's `env` empty to use it:

```json
{
  "default_env": "/path/to/conda/envs/enzyme_score",
  "backends": {
    "esm": {"env": ""},
    "catapro-v2": {"env": ""}
  }
}
```

### Option 2: Separate environments

Create an environment for the shared scripts and separate environments for methods whose dependencies need isolation. This example uses ESM and CataPro-v2:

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

Install a compatible `torch-scatter` in the CataPro-v2 environment as described in `requirements.txt`, and prepare its weights using the next section. Create separate environments for other selected methods as needed, install their dependencies, and configure their tools and weights using the next section. FoldX uses the executable specified by `foldx.binary`; PSSM uses the Python environment running its scoring script.

Enter the environment paths in the configuration, for example:

```json
{
  "default_env": "/path/to/conda/envs/enzyme_score",
  "backends": {
    "esm": {"env": "/path/to/conda/envs/enzyme_esm"},
    "catapro-v2": {"env": "/path/to/conda/envs/enzyme_catapro"}
  }
}
```

These JSON snippets show fields to edit; retain the other methods and fields in the existing configuration. An empty method `env` falls back to `default_env`. A resolvable conda environment name or Python interpreter path can also be used. Activate the shared environment before running `prepare_inputs.py`, `validate.py`, `merge.py`, `fusion.py`, and PSSM. Configure external tool directories or executables as described in the next section; accompanying `*_desc` fields explain the options.

> Before execution, `scripts/validate.py --config config/model_config.json` checks whether all required environments and paths exist. If anything is missing, it prompts the user to either **(1) specify existing paths/envs in `config/model_config.json`**, or **(2) ask the agent to help install/configure them**.

## 3. Model & Tool Download Links

| Method | Official Repository / Link | Manual Download / Registration | Config Keys | Notes | Required inputs |
|---|---|---|---|---|---|
| **CataPro-v2** | [physwzh/CataPro-v2](https://github.com/physwzh/CataPro-v2) (v1: [zchwang/CataPro](https://github.com/zchwang/CataPro)) | Inference code and `model0`/`fold0` weights are bundled in `methods/catapro-v2/CataPro-v2/`; full 10-fold weights are available in the v2 git repo. Download [ProtT5](https://huggingface.co/Rostlab/prot_t5_xl_uniref50) and [MolT5](https://huggingface.co/laituan245/molt5-base-smiles2caption) into `methods/catapro-v2/CataPro-v2/models/` | `catapro-v2.env`, optional `catapro-v2.dir`, `device` | Always infer on the full `inference_group_id` before filtering to `candidate_ids` | Variant sequences, substrate SMILES, and complete inference groups |
| **ESM-2** | [facebookresearch/esm](https://github.com/facebookresearch/esm) | Install `fair-esm`; `esm2_t33_650M_UR50D` auto-downloads to PyTorch cache on first use (pre-cache for offline use) | `esm.env`, `device` | Unmasked full-sequence mean negative log probability (`esm2_nll`, lower is better) | Variant sequence |
| **LigandMPNN** | [dauparas/LigandMPNN](https://github.com/dauparas/LigandMPNN) | **Yes** — repo + model weights | `ligandmpnn.env`, `ligandmpnn.dir` | Bundled wrapper; download weights as described below | Variant sequence, complex structure with a non-water ligand, chain ID, and mutation definitions |
| **FoldX** | Academic license & download: [academic-license-info](https://foldxsuite.crg.eu/academic-license-info) · Terms: [licensing-and-services](https://foldxsuite.crg.eu/licensing-and-services) · [FAQ](https://foldxsuite.crg.eu/faq-page) | **Yes (email registration & academic license required)** | `foldx.binary` | `rotabase.txt` is looked up beside `binary` by default; reproduce mode uses `number_of_runs=3` | Reference structure, chain ID, and mutation definitions |
| **Pythia** | [Wublab/Pythia](https://github.com/Wublab/Pythia) | **Yes** — repo/package and dependencies or executable | `pythia.env`, optional `pythia.dir` or `pythia.binary`, `device` | Falls back to `env` when `binary` is blank; multi-point scores sum single terms (missing if any term missing) | Reference structure and mutation definitions |
| **PSSM** | Conversion tools bundled in `methods/pssm/tools/` | No | `pssm.msa_source`, `pssm.colabfold_api_url` | Outputs `PSSM(mut) − PSSM(WT)` (higher is better) | Mutation definitions and a precomputed PSSM, an MSA, or a reference sequence for online MSA generation |
| **ESM-IF1** | [facebookresearch/esm (inverse_folding)](https://github.com/facebookresearch/esm/tree/main/examples/inverse_folding) | Install inverse-folding deps; `esm_if1_gvp4_t16_142M_UR50` auto-downloads (pre-cache for offline use) | `esm-if1.env`, `esm-if1.dir`, `device` | Requires `protein_pdb` or `complex_pdb` and `chain_id`; outputs `LL(mut) − LL(WT)` (higher is better) | Variant sequence, reference structure, and chain ID |

PSSM defaults to the ColabFold MMseqs2 online API to fetch a `.a3m` from the WT reference. Supply your own `.a3m` via `msa_path` or a precomputed matrix via `pssm_path` in `targets.csv`. Conversion tools are bundled in `methods/pssm/tools/`.

## 4. Usage

After cloning LigandMPNN, run `bash get_model_params.sh ./model_params` inside its repository to download the weights. The fitness wrapper is bundled at `methods/ligandmpnn/fitness_ligandmpnn.py`.

The Pythia repository already includes `pythia/pythia-c.pt` and `pythia/pythia-p.pt`. Install its package and dependencies with pip, or set `pythia.dir` to the cloned repository and use an environment with its dependencies.

### Input format and preparation

Prepare a UTF-8 CataPro-v2 CSV with these nonempty columns:

| Column | Meaning |
|---|---|
| `Enzyme_id` | Enzyme identifier, shared by rows for the same enzyme and substrate |
| `type` | Variant name; label the wild type `WT` or `wt` when included |
| `sequence` | Full protein amino acid sequence |
| `smiles` | Substrate SMILES string |

Example (sequences are illustrative only):

```csv
Enzyme_id,type,sequence,smiles
enzyme1,WT,MAKLV,CCO
enzyme1,K3A,MAALV,CCO
```

Input requirements:

- **Groups and wild type**: Rows are grouped by `Enzyme_id` and `smiles`. The current preparation script requires a wild-type row in each group, labeled `WT` or `wt` in `type`; multiple wild-type rows in a group must have the same sequence. Without a wild-type row, the script cannot infer mutations and stops.
- **Mutation definitions**: The script derives mutations by comparing each variant with the wild-type sequence. For example, `K3A` means K at position 3 of the reference is replaced by A. Sequences with different lengths trigger a warning and substitutions are not inferred.
- **Structure reference**: For structure-based methods, supply a PDB or mmCIF structure consistent with the mutation reference sequence, preferably a wild-type enzyme–substrate complex. The original residue, chain, and residue numbering at each mutation site must correspond to the structure; mismatches can cause FoldX failures or missing Pythia scores.
- **Optional inputs**: The CSV may include `structure_path`, `chain_id`, `msa_path`, and `pssm_path`; relative paths resolve against the CSV directory. PSSM accepts a supplied MSA, a precomputed matrix, or the default online MSA service.

Generate `plan.json`, target and variant tables, and a preparation report:

```bash
python3 scripts/prepare_inputs.py --input input.csv --out-dir prepared --structure complex.cif --chain-id A
```

Omit `--structure` and `--chain-id` as appropriate. `--structure` applies to a single enzyme–substrate group; for multiple groups specify `structure_path` and `chain_id` in the CSV. The report checks the structure chain against WT and records ligand presence; `--strict-structure` makes missing or mismatched structures errors. See the [input schema](schemas/inputs.md) for details.

### Option A: Use via a Skill-enabled LLM

First prompt to send to the agent:

> Use the `Enzyme_mutant_scoring` skill at `/home/wangzhihao/apps/enzyme_score` to run multi-metric enzyme variant scoring for our project. Follow the workflow in its `SKILL.md` and tell me the results of your initial checks and what I need to provide before we begin.

### Option B: Run via CLI

```bash
# 1. Validate plan, inputs, sample size, and backend readiness
python3 scripts/validate.py --plan prepared/plan.json --config config/model_config.json --out run/validation.json

# 2. Run selected scoring scripts (each supports --dry-run)
python3 methods/catapro-v2/score.py --plan prepared/plan.json --config config/model_config.json --out-dir run/catapro-v2
python3 methods/esm/score.py        --plan prepared/plan.json --config config/model_config.json --out-dir run/esm
python3 methods/ligandmpnn/score.py --plan prepared/plan.json --config config/model_config.json --out-dir run/ligandmpnn
python3 methods/foldx/score.py      --plan prepared/plan.json --config config/model_config.json --out-dir run/foldx
python3 methods/pythia/score.py     --plan prepared/plan.json --config config/model_config.json --out-dir run/pythia
python3 methods/pssm/score.py       --plan prepared/plan.json --config config/model_config.json --out-dir run/pssm
python3 methods/esm-if1/score.py    --plan prepared/plan.json --config config/model_config.json --out-dir run/esm-if1

# 3. Merge outputs
python3 scripts/merge.py --plan prepared/plan.json --scores-dir run --out-dir run/merged

# 4. Hard filter, Z-score standardize (ddof=0, complete_case), and rank
python3 scripts/fusion.py --plan prepared/plan.json --scores run/merged/scores_long.csv --out-dir run/fusion
```

Fusion uses a weighted average of oriented per-group Z-scores (default `ddof=0`, `complete_case`):
- **Reproduce mode** (e.g. `benchmark-bglb`): equal weights across all 7 methods with fixed directions `CataPro+`, `ESM−`, `LigandMPNN−`, `FoldX−`, `Pythia−`, `PSSM+`, `ESM-IF1+`.
- **Target mode**: `plan.json` specifies the target endpoint, directions, non-negative weights, and optional hard `filters`.

## 5. Sample Size Guidance

- **Prefer multiple sites/variants** (e.g., target-site saturation mutagenesis: `sites × 19`). Full-length saturation is cheap for PSSM/Pythia/LigandMPNN; confirm target sites first when using heavier methods like FoldX.
- **`n == 1` (e.g., WT only)**: Skip Z-score fusion; only `catapro-v2` (absolute estimate without intra-group centering gain) and `esm` (absolute sequence mean NLL) have standalone value. The other 5 methods measure relative changes vs WT.
- **`2 <= n < 5`**: Validation and fusion emit warnings about unstable Z-score variance and weak `catapro-v2` centering signal.

## 6. Unit Tests

```bash
python3 -m unittest discover -s tests -v
```

## Notes

- **Natural-language workflow**: Use the built-in skill to describe an optimization goal and have an AI agent help choose methods, prepare a plan, check inputs and configuration, run scoring, and interpret results.
- **Installation and existing tools**: The repository provides acquisition links, configuration guidance, and usage requirements for each method. Ask an AI agent to help install and configure the tools, or add paths and environments for existing installations to the configuration file.
- **Clear execution guidance**: The built-in skill defines objectives, steps, inputs, outputs, and error handling in advance, helping an agent reduce repeated planning and information searches and save tokens during execution.
- **Extensible scoring workflow**: Methods run independently and use a common output format, allowing additional scoring tools to be integrated. New methods require an adapter and updates to method registration, validation, and related code; configuration alone is not sufficient.
- **Flexible filtering and reranking**: Select methods, adjust score directions and weights, set hard filters, add scores, or rerank existing results.
- **Traceable results and resumption**: Raw scores, missing-value reasons, and each method's contribution to the composite score are retained. The skill can inspect existing outputs and resume unfinished steps.

Full-length single-point saturation variants can be previewed and generated with `scripts/generate_saturation.py`. Use `scripts/prescreen.py` to filter variants before expensive scoring and create a formal plan containing only WT and passed variants. Keep prescreening and formal scoring outputs in separate directories when merging scores.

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
