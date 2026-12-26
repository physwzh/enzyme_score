---
name: enzyme-scoring
description: Plan, validate, merge, and rank enzyme variant scores.
---
# Enzyme scoring

The LLM handles intent recognition, `plan.json` generation, and result interpretation; the scripts handle deterministic validation, merging, and fusion. Use `schemas/plan.schema.json` as the plan contract, `schemas/inputs.md` and `schemas/outputs.md` for tables, and `config/model_config.json` for backend configuration.

## Standard Interaction Workflow (5-Stage SOP)

### Stage 1: Startup and Tool Self-Check (Agent-initiated, strictly scoped)

1. **Read only** this `SKILL.md` and `config/model_config.json`.
2. **Check only the items recorded in `config/model_config.json` and the built-in default directories**:
   - Whether the runtime environment exists (`default_env` / per-method `env`, recommended default conda environment **`enzyme_score`**).
   - Whether the recorded directories/files exist (for `catapro-v2`, check `prot_t5_xl_uniref50` and `molt5-base-smiles2caption` under the bundled `methods/catapro-v2/CataPro-v2/models/`; `ligandmpnn.dir`, `foldx.binary`, `pythia.binary`/`env`, `esm-if1.dir`; `pssm` defaults to `colabfold_api`).
   - **Never search the whole disk or across directories** (do not use `find`, `locate`, or guessed paths to hunt for existing software/weights on the user's machine).
3. **Report the self-check results**: if everything exists, proceed to Stage 2; if any entry is empty or any path is missing, **stop troubleshooting immediately and notify the user**, offering two options: **(1) the user directly provides/fills in the existing file paths or conda environment**, or **(2) the agent installs/downloads to the specified location on this machine**.
   - **Write back the configuration (mandatory)**: whether the user provided existing paths or the agent finished downloading models and setting up environments, **update `config/model_config.json` immediately** afterwards with the newly prepared environment names (`default_env` / per-method `env`), tool directories (`dir`), or executables (`binary`), so that subsequent self-checks and reruns can reuse them directly.
   > If a single `enzyme_score` environment has dependency conflicts (e.g., `torch-geometric` vs `transformers`), you can specify separate conda environments per method in `config/model_config.json`.

### Stage 2a: Confirm Basic Requirements with the User (Ask All 3 at Once)
Keep this turn concise. **Do NOT explain prescreening methods, thresholds, or terminal-exclusion parameters yet, and do NOT jump to Stage 3 if the user chooses saturation mutagenesis.**
1. **Which enzyme property should be optimized?** (briefly introduce each model's applicable scenarios to the user)
   - **Balanced**: `esm` (ESM-2), `esm-if1`, `ligandmpnn`, `pssm` (reflect evolutionary conservation and sequence/structure fitness).
   - **Enzyme kinetics**: `catapro-v2` (directly predicts `kcat`, `Km`, `kcat/Km`), `esm` (no explicit kinetics attributes, but studies have shown its scores correlate with enzyme activity).
   - **Thermostability**: `foldx`, `pythia`.
   - **Default Z-score weight presets** (see `config/profiles/`; `fusion.py` normalizes automatically over the actually selected models):

   | Optimization goal | Profile | `catapro-v2` | `esm` | `esm-if1` | `ligandmpnn` | `pssm` | `foldx` | `pythia` |
   |---|---|---|---|---|---|---|---|---|
   | **Overall capability** (default) | `target-default` | 1/7 | 1/7 | 1/7 | 1/7 | 1/7 | 1/7 | 1/7 |
   | **Enzyme activity-biased** | `target-activity` | **0.22** | **0.20** | 0.12 | 0.08 | **0.20** | **0.09** | **0.09** |
   | **Thermostability-biased** | `target-stability` | **0.06** | **0.06** | **0.20** | **0.20** | 0.08 | **0.20** | **0.20** |

   > If stability is a hard requirement, add `filters` in `plan.json` to filter before ranking; if the goal is to lower `Km`, set the `catapro-v2` `log10_km` direction to `-1`.
2. **Which models to use?**: by default **run all 7**; the user may also specify a subset.
3. **Input files and mutation scope**:
   - Required: a **CataPro-v2 format CSV** (`Enzyme_id, type, sequence, smiles`, and **each group must contain a `WT`/`wt` row**).
   - If structure-dependent methods are included (`ligandmpnn`/`foldx`/`pythia`/`esm-if1`): provide a `.cif` or `.pdb` (an **enzyme+substrate complex structure** is recommended).
   - If `pssm` is included: a `.a3m` is fetched automatically via the ColabFold API by default; you may also supply your own `.a3m` / `.pssm`.
   - **Mutation scope** (ask the user to pick one; **do not mention prescreening advice in this turn**):
     - **CSV variants only**: score only the variants already listed in the CSV → proceed directly to **Stage 3**.
     - **Targeted-site saturation mutagenesis**: generate single-point saturation variants around user-specified sites → pause and go to **Stage 2b**.
     - **Full-length single-point saturation scan**: generate all single-point substitutions across the full WT sequence → pause and go to **Stage 2b**.

### Stage 2b: Follow-Up for Saturation Mutagenesis (Required Before Stage 3)
Only trigger this turn **after** the user has replied to Stage 2a and selected either targeted-site saturation mutagenesis or a full-length saturation scan. **Do NOT start Stage 3 until the user confirms this follow-up.**

- **If the user chose targeted-site saturation mutagenesis**:
  1. Ask which 1-based WT positions or ranges to mutate (e.g., `15,28,36` or `11-90`) and any positions to exclude.
  2. Run `scripts/generate_saturation.py --input input.csv --positions ... [--exclude-positions ...] --preview-only` to report the exact per-group scale (`1 WT + selected_standard_positions * 19` variants).
  3. Only if the selected scale is large and includes slow methods (such as FoldX), ask whether to prescreen first; otherwise ask for confirmation to proceed to **Stage 3**.

- **If the user chose a full-length single-point saturation scan**:
  1. First run `scripts/generate_saturation.py --input input.csv --preview-only` and report each group's WT length, skipped non-standard positions (if any), and total sequence count (`1 WT + selected_standard_positions * 19` variants).
  2. Now explain the compute cost and present these options in detail:
     - **Recommended — lightweight prescreening first, then formal scoring**: explain what each prescreening signal means and offer adjustable starting thresholds (explicitly note they are starting recommendations, not universal cutoffs):
       - `pythia:pythia_score<=3` — exclude variants predicted to be strongly destabilizing (lower Pythia score is better; requires a structure matching the WT reference state).
       - `pssm:pssm_delta>=-6` — exclude evolutionarily disfavored substitutions relative to WT (higher `pssm_delta` is better; requires a matching PSSM, MSA, or ColabFold API).
       - `--exclude-nterm 10 --exclude-cterm 10` — skip the first and last 10 WT positions (1-based numbering) if flexible termini are not target regions.
       - Rules can be used individually or combined (AND semantics: a variant must pass all selected rules). Missing, skipped, or errored scores are never silently treated as passing; they are reported separately.
       - After prescreening, `scripts/prescreen.py` builds a shrunk formal input set (`WT + passed variants`) and `plan.json` so **CataPro-v2 and all subsequent methods run only on the shrunk inference group**.
     - **Full scan with all selected methods**: keep every generated variant and run all selected methods (warn that FoldX runtime scales strongly with variant count).
     - **Full scan without FoldX**: keep every generated variant and run all selected methods except FoldX.
     - **Custom combination**: user specifies their own prescreening methods, thresholds, inclusion/exclusion positions, and formal scoring methods.
  3. Wait for the user to confirm the chosen option, rules, and thresholds before proceeding to **Stage 3**.

### Stage 3: Input Conversion and Pre-checks
1. Run `python3 scripts/prepare_inputs.py --input input.csv --out-dir prepared [--structure complex.cif] [--chain-id A] [--methods ...]`:
   - Validate the `WT` row of each group and derive mutation names automatically; convert `.cif` to `.pdb` automatically when needed.
   - Check whether the structure chain sequence matches the CSV WT and whether a non-water ligand is present. If residues are missing or inconsistent, suggest replacing the structure and recommend using **AlphaFold3, Boltz-2, OpenDDE, or Protenix** to predict a complete **enzyme+substrate complex structure** (`--strict-structure` turns this into a fatal error).
2. Run `python3 scripts/validate.py --plan prepared/plan.json --config config/model_config.json --out run/validation.json`.
3. **Confirm execution environment and scheduling (must be confirmed with the user)**:
   - Before running the scoring tasks in the next step, proactively detect whether a job scheduler is installed and whether a GPU is available (`command -v nvidia-smi && nvidia-smi -L`).
   - Report the detection results to the user and **explicitly ask where to run the prediction tasks**: local CPU / local GPU, or submission to a specified queue/node (e.g., the user's preferred partition and excluded nodes).
4. Briefly restate the plan (goals, weights, selected models, sample-size warnings, execution location and device) and **start running only after the user confirms**.

### Stage 4: Run Scoring, Merging, and Fusion
Run in sequence (each method can be run individually as needed):
```bash
python3 methods/<id>/score.py --plan prepared/plan.json --config config/model_config.json --out-dir run/<id>
python3 scripts/merge.py --plan prepared/plan.json --scores-dir run --out-dir run/merged
python3 scripts/fusion.py --plan prepared/plan.json --scores run/merged/scores_long.csv --out-dir run/fusion
```
> **Execution efficiency principle**: run each `methods/<id>/score.py` directly with the command; **do not read the script sources one by one before any error occurs**; only investigate the corresponding code and `methods/<id>/SKILL.md` when a method actually fails. Keep every CataPro-v2 `inference_group_id` intact in one run (do not split into sub-jobs; no need to mention this proactively unless the user requests splitting, in which case warn that it causes inconsistent predictions).

### Stage 5: Result Interpretation, Recommendation, and Iterative Follow-up
1. **Summarize overall and per-method results** (citing `run/fusion/ranked.csv`, `run/fusion/excluded.csv`, and `run/fusion/summary.json`):
   - Report the overall top candidates, WT baseline rank/score, raw scores, Z-score contributions, and conflicting metrics (e.g., high `kcat/Km` but unfavorable `foldx`).
   - **List the Top 5 variants for each individual scoring method**, sorted strictly in each method's favorable direction (higher-is-better for `catapro-v2` `log10_kcat`/`log10_kcat_km`, `pssm`, `esm-if1`; lower-is-better for `foldx`, `pythia`, `esm`, `ligandmpnn`, and `catapro-v2` `log10_km` when lowering `Km`).
   - **List candidates with missing scores or those removed by hard filtering (`excluded.csv`) separately with reasons; never mix them into the formal ranking**.
2. **Provide reasoned recommendations (top 30% pool)**:
   - Do not simply copy the top composite ranks mechanically; combine the scores with biochemical understanding of the enzyme, substrate, site distribution, physicochemical changes, method consensus/conflicts, and WT comparison.
   - **Candidate pool boundary**: select recommended variants (excluding WT itself) strictly from the **top 30% of the overall ranking** (`ceil(0.30 * N)`; for small sets, keep at least the top 3–5 eligible variants while noting any candidate ranked below WT).
   - **No fabrication without research**: when no literature lookup has been performed, base reasoning strictly on the scoring evidence, sequence/structure inputs, and context already provided by the user—never invent unverified literature claims or catalytic residue numbers.
3. **Ask whether to perform further enzyme research (default: no)**:
   - Explicitly ask the user whether they want further literature/database research on this enzyme (e.g., catalytic residues, substrate pocket, published mutations) to refine the recommendations, noting that the default is **no**.
   - **If the user declines (default)**: immediately save a summary report to `run/fusion/mutation_recommend.md` (or the user's preferred path) containing: output file paths (`ranked.csv`, `excluded.csv`, `summary.json`), overall top candidates and WT baseline, per-method Top 5 tables, recommended mutations from the top 30% with rationale and conflict/risk notes, and a summary of excluded/missing candidates.
   - **If the user opts in**: gather verified domain/literature information (citing sources), refine the recommendations within the top 30% pool, and then save `mutation_recommend.md` including the cited references.
4. **Iterative follow-up intents**: `score` (full scoring workflow), `add_scores` (run additional methods; `catapro-v2` must still keep the complete `inference_group_id`), `rerank` (re-rank by only changing weights/directions/filters), `explain` (interpret existing results directly).

## Interruption Recovery and Resuming Progress

When a task was not completed in one go due to environment/tool installation, error troubleshooting, or session interruption, and the user expresses a similar intent such as **"continue the multi-metric enzyme scoring"**, the Agent must return to the main workflow as follows:
1. **Check existing artifacts and status**: inspect the generated `prepared/` (`plan.json`, `targets.csv`, `variants.csv`, `prepare_report.json`), `run/validation.json`, per-method directories `run/<id>/{scores_long.csv,run_meta.json}`, `run/merged/`, and `run/fusion/` under the current working directory.
2. **Report current progress to the user**: clearly list the **completed** steps/methods (with valid row counts or missing data) and the **incomplete** steps/methods (with blocking reasons, e.g., environment not ready or not yet executed).
3. **Resume from the breakpoint**: skip fully completed steps and methods (e.g., `scores_long.csv` already exists and is not a `--dry-run` artifact), fill in only the missing parts, and continue with `merge.py` → `fusion.py` → result interpretation.

## Sample Size and Applicability Notes

- **Planning advice**: prefer guiding the user to evaluate multiple design sites/mutations at once; recommend saturation mutagenesis around the target sites (`selected sites × 19` amino acids). If only lightweight/full-scan methods such as PSSM, Pythia, or LigandMPNN (after caching structures) are used, full-length saturation mutagenesis can be the default; if time-consuming structure methods like FoldX are included, state the computational scale first and suggest confirming the target sites or pre-screening with lightweight methods.
- **`n == 1` (e.g., wild-type WT only)**: skip Z-score fusion ranking; do not interpret `composite_score = 0.0` as a valid ranking. Only `catapro-v2` (absolute kinetics estimate, but without within-group centering gains) and `esm` (absolute mean negative log probability of the full sequence) carry standalone numerical meaning; the other 5 methods (`pssm`, `esm-if1`, `pythia`, `foldx`, `ligandmpnn`) mainly measure mutation effects relative to WT and are not for ranking a single WT.
- **`2 <= n < 5` (small sample)**: keep the computation but must warn explicitly — the Z-score variance estimate is unstable and sensitive to extremes, and the `catapro-v2` within-group centering signal is weak; suggest adding control variants or expanding the mutation set.
- **`n >= 5`**: perform Z-score standardization and composite ranking as normal.

In reproduce mode use the benchmark profile (`benchmark-bglb`) and preserve its locked settings. In target mode choose endpoint directions and weights explicitly. Paths in the plan and table fields are relative to the plan directory.

### Saturation mutagenesis and prescreening (execution reference)

Follow the progressive questioning in **Stage 2a → Stage 2b** above (do not disclose prescreening thresholds during Stage 2a). Once the user confirms a saturation or prescreening plan in Stage 2b:

- Generate variants with `scripts/generate_saturation.py` (`--preview-only`, `--positions`, `--exclude-positions`, `--exclude-nterm`, `--exclude-cterm`, `--report`, `--output`).
- Run lightweight prescreening methods into `run/prescreen/`, then run `scripts/prescreen.py --plan prepared/plan.json --scores run/prescreen/scores_long.csv --out-dir run/formal_inputs/` to write the shrunk `plan.json`, `targets.csv`, `variants.csv` (`WT + passed` only), `prescreen_report.csv`, and `prescreen_summary.json`.
- Run formal scoring (including CataPro-v2) from `run/formal_inputs/plan.json` into `run/formal/`, and merge only the intended formal directory so prescreening and formal runs do not mix. Use `--reuse-scores` only when those scores are valid for the formal run.

Directory roles: `run/prescreen/` contains lightweight prescreen scores; `prescreen.py --out-dir run/formal_inputs/` writes the shrunk plan and tables; `run/formal/` contains formal scoring outputs.
