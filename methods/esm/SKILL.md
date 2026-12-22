# ESM-2 / ESM-2

Computes the mean negative log probability over the unmasked sequence. Use for sequence plausibility scoring; `esm2_nll` is lower-is-better and has reproduce direction `-1`. Required input: variant `sequence`. Configure `model_name` (default `esm2_t33_650M_UR50D`) and optional `device`.

CLI: `python3 methods/esm/score.py --plan plan.json --config model_config.json --out-dir run/esm [--dry-run]`. Output `scores_long.csv` contains `esm2_nll = mean(-log p(x_i | x))` over sequence tokens. Missing sequence is a `missing` row with a reason; model/import failures exit non-zero. Dry-run does not import or invoke the model backend.
