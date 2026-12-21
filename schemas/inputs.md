# Inputs

The plan is a JSON object with `schema_version`, `intent`, `mode`, `inputs`, `selection`, `methods`, and `fusion`. `inputs.targets` and `inputs.variants` are required CSV paths; `inputs.residue_map` is optional. Relative paths, including structure paths in tables, resolve against the plan directory. `selection.target_ids` and `selection.candidate_ids` are optional arrays; empty arrays mean all. Each method is an object with `id`, optional `score_name`, `weight`, `direction`, and `params`. `fusion.group_by` defaults to target and substrate, `ddof` to 0, and `missing_policy` to `complete_case`. `profile` identifies a bundled profile or a path relative to the plan. Top-level `filters` contains `{ "method": ..., "score_name": ..., "op": "<=", "value": 2.0 }` objects.

CSV files use UTF-8 with headers:

- targets: `target_id,enzyme_id,substrate_id,smiles,reference_fasta,protein_pdb,complex_pdb,chain_id,msa_path,pssm_path`
- variants: `variant_id,target_id,substrate_id,inference_group_id,reference_id,mutations,sequence,is_reference`
- residue map: `target_id,chain_id,seq_pos,pdb_residue_id,insertion_code,wt_aa`

Blank cells represent missing inputs. Keep the full inference group when running CataPro-v2; candidate filtering is performed after scores are generated. Backend configuration expands environment variables in strings. The validator checks paths to structure files by default and reports absent files as warnings; `--no-check-files` disables that check.
