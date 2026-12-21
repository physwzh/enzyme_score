# PSSM / PSSM

Score substitutions against a PSSM matching the target WT sequence. Supply `pssm_path` for a precomputed matrix or `msa_path` in `targets.csv` for a user-provided `.a3m`. By default, the ColabFold MMseqs2 online API fetches a `.a3m` from the WT reference sequence (`is_reference` or `reference_fasta`). Conversion tools are bundled in `methods/pssm/tools/`. Generated alignments and matrices are cached per target under the output directory.

CLI: `python3 methods/pssm/score.py --plan plan.json --config model_config.json --out-dir run/pssm [--dry-run]`. The score sums `PSSM[pos, alt] - PSSM[pos, wt]` and is higher-is-better. Dry-run does not call the API or rebuild matrices.
