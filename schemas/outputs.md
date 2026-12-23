# Outputs

Method outputs are UTF-8 `scores_long.csv` files with columns `variant_id,target_id,substrate_id,method,score_name,raw_score,status,reason,provenance_id`. Status is `ok`, `missing`, `skipped`, or `error`. Raw scores retain their original direction and scale.

Merge writes `scores_long.csv`, `scores_wide.csv`, and `merge_summary.json`. The wide table uses `<method>__<score_name>` columns for successful scores. Fusion writes `ranked.csv` and `summary.json`: z-scores are direction-adjusted; contributions include normalized weights. Standardization uses eligible complete candidates in each group after hard filters. Zero variance produces zero z-scores. Incomplete and filtered candidates remain visible without composite or rank. The summary records missing counts, effective weights, top candidates, per-candidate extreme contributions, and conflicts.

Saturation generation writes a CataPro-v2 CSV and an optional JSON scale report. Prescreening writes `prescreen_report.csv` with individual rule outcomes, `prescreen_summary.json` with group and rule counts, and a formal plan with a shrunk `variants.csv` containing only references and passed variants. Optional reused scores are written separately under `reused_scores/`.

The summary includes `groups`, `totals`, independent `per_rule_counts`, `zero_passing_groups`, and `catapro_inference_group_note`; reused scores add `reused_scores_path` and `reused_scores_rows`.
