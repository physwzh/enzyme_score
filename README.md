# enzyme-scoring

[中文文档](README.zh-CN.md)

`enzyme-scoring` is a **lightweight, scheduler-agnostic** skill package for multi-tool enzyme variant scoring and ranking:

- **LLM** handles intent recognition, `plan.json` generation, result interpretation, and candidate recommendations.
- **Deterministic scripts** handle validation, per-method scoring, merging, hard filtering, and Z-score weighted fusion.
- Every scoring script is a **single foreground CLI command** that can be run locally or wrapped by whatever execution manager the user prefers.

## 1. Directory Structure

```text
enzyme-scoring/
├── SKILL.md                     # Top-level skill instructions (for LLM)
├── README.md                    # English documentation (this file)
├── README.zh-CN.md              # 中文说明文档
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
│   ├── validate.py              # Plan, table, sample-size, and backend readiness checks
│   ├── merge.py                 # Merge per-method scores_long.csv outputs
│   └── fusion.py                # Hard filters, Z-score standardization, and weighted ranking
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

Create a shared conda environment named **`enzyme_score`** for Python-dependent methods:

```bash
conda create -n enzyme_score python=3.11 -y
conda activate enzyme_score
pip install numpy pandas
```

Edit `config/model_config.json` and fill in local paths.

Notes:
- `default_env` sets the default conda environment name (or env directory / interpreter path) shared by Python-based methods (recommended: `"enzyme_score"`).
- Configure downloaded tools with their directory or executable path (`ligandmpnn.dir`, `esm-if1.dir`, `foldx.binary`); `catapro-v2.dir` is optional.
- Each parameter is documented inline by its accompanying `*_desc` field.

> Before execution, `scripts/validate.py --config config/model_config.json` checks whether all required environments and paths exist. If anything is missing, it prompts the user to either **(1) specify existing paths/envs in `config/model_config.json`**, or **(2) ask the agent to help install/configure them**.

## 3. Model & Tool Download Links

| Method | Official Repository / Link | Manual Download / Registration | Config Keys | Notes |
|---|---|---|---|---|
| **CataPro-v2** | [physwzh/CataPro-v2](https://github.com/physwzh/CataPro-v2) (v1: [zchwang/CataPro](https://github.com/zchwang/CataPro)) | Inference code and `model0`/`fold0` weights are bundled in `methods/catapro-v2/CataPro-v2/`; full 10-fold weights are available in the v2 git repo. Download [ProtT5](https://huggingface.co/Rostlab/prot_t5_xl_uniref50) and [MolT5](https://huggingface.co/laituan245/molt5-base-smiles2caption) into `methods/catapro-v2/CataPro-v2/models/` | `catapro-v2.env`, optional `catapro-v2.dir`, `device` | Always infer on the full `inference_group_id` before filtering to `candidate_ids` |
| **ESM-2** | [facebookresearch/esm](https://github.com/facebookresearch/esm) | Install `fair-esm`; `esm2_t33_650M_UR50D` auto-downloads to PyTorch cache on first use (pre-cache for offline use) | `esm.env`, `device` | Unmasked full-sequence mean negative log probability (`esm2_nll`, lower is better) |
| **LigandMPNN** | [dauparas/LigandMPNN](https://github.com/dauparas/LigandMPNN) | **Yes** — repo + model weights | `ligandmpnn.env`, `ligandmpnn.dir` | Bundled wrapper; download weights as described below |
| **FoldX** | Academic license & download: [academic-license-info](https://foldxsuite.crg.eu/academic-license-info) · Terms: [licensing-and-services](https://foldxsuite.crg.eu/licensing-and-services) · [FAQ](https://foldxsuite.crg.eu/faq-page) | **Yes (email registration & academic license required)** | `foldx.binary` | `rotabase.txt` is looked up beside `binary` by default; reproduce mode uses `number_of_runs=3` |
| **Pythia** | [Wublab/Pythia](https://github.com/Wublab/Pythia) | **Yes** — repo/package and dependencies or executable | `pythia.env`, optional `pythia.dir` or `pythia.binary`, `device` | Falls back to `env` when `binary` is blank; multi-point scores sum single terms (missing if any term missing) |
| **PSSM** | Conversion tools bundled in `methods/pssm/tools/` | No | `pssm.msa_source`, `pssm.colabfold_api_url` | Outputs `PSSM(mut) − PSSM(WT)` (higher is better) |
| **ESM-IF1** | [facebookresearch/esm (inverse_folding)](https://github.com/facebookresearch/esm/tree/main/examples/inverse_folding) | Install inverse-folding deps; `esm_if1_gvp4_t16_142M_UR50` auto-downloads (pre-cache for offline use) | `esm-if1.env`, `esm-if1.dir`, `device` | Requires `protein_pdb` or `complex_pdb` and `chain_id`; outputs `LL(mut) − LL(WT)` (higher is better) |

PSSM defaults to the ColabFold MMseqs2 online API to fetch a `.a3m` from the WT reference. Supply your own `.a3m` via `msa_path` or a precomputed matrix via `pssm_path` in `targets.csv`. Conversion tools are bundled in `methods/pssm/tools/`.

## 4. Usage

After cloning LigandMPNN, run `bash get_model_params.sh ./model_params` inside its repository to download the weights. The fitness wrapper is bundled at `methods/ligandmpnn/fitness_ligandmpnn.py`.

The Pythia repository already includes `pythia/pythia-c.pt` and `pythia/pythia-p.pt`. Install its package and dependencies with pip, or set `pythia.dir` to the cloned repository and use an environment with its dependencies.

### Option A: Use via a Skill-enabled LLM
Place `enzyme-scoring/` in your AI tool's skill directory and describe your goal in natural language (e.g., *"Screen these BglB candidates for higher `kcat` with higher weight on stability"*). The LLM follows `SKILL.md` to generate `plan.json`, run validation, execute scoring scripts, fuse results, and interpret candidates.

### Option B: Run via CLI

```bash
# 1. Validate plan, inputs, sample size, and backend readiness
python3 scripts/validate.py --plan plan.json --config config/model_config.json --out run/validation.json

# 2. Run selected scoring scripts (each supports --dry-run)
python3 methods/catapro-v2/score.py --plan plan.json --config config/model_config.json --out-dir run/catapro-v2
python3 methods/esm/score.py        --plan plan.json --config config/model_config.json --out-dir run/esm
python3 methods/ligandmpnn/score.py --plan plan.json --config config/model_config.json --out-dir run/ligandmpnn
python3 methods/foldx/score.py      --plan plan.json --config config/model_config.json --out-dir run/foldx
python3 methods/pythia/score.py     --plan plan.json --config config/model_config.json --out-dir run/pythia
python3 methods/pssm/score.py       --plan plan.json --config config/model_config.json --out-dir run/pssm
python3 methods/esm-if1/score.py    --plan plan.json --config config/model_config.json --out-dir run/esm-if1

# 3. Merge outputs
python3 scripts/merge.py --plan plan.json --scores-dir run --out-dir run/merged

# 4. Hard filter, Z-score standardize (ddof=0, complete_case), and rank
python3 scripts/fusion.py --plan plan.json --scores run/merged/scores_long.csv --out-dir run/fusion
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

## Prepare CataPro-v2 inputs

Start with a CataPro-v2 CSV containing a `WT`/`wt` row for every enzyme and substrate pair, and optionally a `.cif` or `.pdb` structure. Run `python scripts/prepare_inputs.py --input input.csv --out-dir prepared`, then `validate.py`, `score.py`, `merge.py`, and `fusion.py`. The preparation report checks the structure sequence against the CSV WT. For missing or incomplete structures, consider predicting a complete enzyme + substrate complex with AlphaFold3, Boltz-2, OpenDDE, or Protenix. Use `--strict-structure` to fail on missing or mismatched structures.
