# ESM-IF1 / ESM-IF1

Computes sequence-likelihood differences from a protein structure. Use when protein structure and chain identity are known. Required target inputs: `protein_pdb` or `complex_pdb`, and `chain_id`; variant sequence is also required. Configure `env`, `dir`, and optional `device`.

CLI: `python3 methods/esm-if1/score.py --plan plan.json --config model_config.json --out-dir run/esm-if1 [--dry-run]`. Output `esmif1_dll` is `LL(mut) - LL(WT)`, higher-is-better (reproduce direction `+1`). Missing structure or chain yields a `missing` row with a reason; backend failures exit non-zero. Dry-run does not invoke the model script.
