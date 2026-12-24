import argparse
import operator
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common.constants import DIRECTIONS, SCORE_NAMES, SCORES_LONG_COLUMNS
from common.io_utils import atomic_write_csv, atomic_write_json, read_csv, resolve_path
from common.plan_utils import load_plan, load_profile, validate_plan_structure


KEYS = ["variant_id", "target_id", "substrate_id"]
OPS = {"<": operator.lt, "<=": operator.le, ">": operator.gt, ">=": operator.ge, "==": operator.eq, "!=": operator.ne}


def fuse(plan_path, scores_path, out_dir):
    plan, base = load_plan(plan_path)
    errors, _ = validate_plan_structure(plan)
    if errors:
        raise ValueError("; ".join(errors))
    profile = None
    methods = plan["methods"]
    settings = dict(plan["fusion"])
    if plan["mode"] == "reproduce" and plan.get("profile"):
        name = plan["profile"]
        local = resolve_path(name, base)
        profile = load_profile(local if local.is_file() else name, Path(__file__).resolve().parents[1])
        if profile.get("locked", False):
            if {item["id"] for item in methods} != {item["id"] for item in profile["methods"]}:
                raise ValueError("profile requires its complete method set")
            configured = {item["id"]: item for item in methods}
            methods = [{**configured[item["id"]], **item} for item in profile["methods"]]
            settings = {**settings, **profile.get("fusion", {})}
        else:
            settings = {**profile.get("fusion", {}), **settings}
    if not methods:
        raise ValueError("fusion requires at least one method")
    for item in methods:
        item.setdefault("score_name", SCORE_NAMES[item["id"]][0])
        item.setdefault("weight", 1.0)
        item.setdefault("direction", DIRECTIONS[item["id"]])
        if plan["mode"] == "reproduce":
            item["direction"] = DIRECTIONS[item["id"]]
    total = sum(item["weight"] for item in methods)
    if total <= 0:
        raise ValueError("method weights must sum to a positive number")
    data = read_csv(scores_path)
    missing = set(SCORES_LONG_COLUMNS) - set(data.columns)
    if missing:
        raise ValueError(f"missing score columns: {', '.join(sorted(missing))}")
    group = settings.get("group_by", ["target_id", "substrate_id"])
    if not set(group).issubset(KEYS):
        raise ValueError("group_by columns must be score identity columns")
    rows = data[KEYS].drop_duplicates().copy()
    target_ids = plan["selection"].get("target_ids", [])
    if target_ids:
        rows = rows[rows["target_id"].isin(target_ids)]
    candidates = plan["selection"].get("candidate_ids", [])
    if candidates:
        rows = rows[rows["variant_id"].isin(candidates)]
    selected = {(item["id"], item["score_name"]) for item in methods}
    selected.update((item["method"], item["score_name"]) for item in plan.get("filters", []))
    for method, score in sorted(selected):
        column = f"{method}__{score}"
        part = data[(data["method"] == method) & (data["score_name"] == score) & (data["status"] == "ok")][KEYS + ["raw_score"]].copy()
        part["raw_score"] = pd.to_numeric(part["raw_score"], errors="coerce").replace([np.inf, -np.inf], np.nan)
        if (part.groupby(KEYS, dropna=False)["raw_score"].nunique(dropna=False) > 1).any():
            raise ValueError(f"conflicting scores for {column}")
        part = part.drop_duplicates(KEYS).rename(columns={"raw_score": column})
        rows = rows.merge(part, on=KEYS, how="left")
    reference_ids = set()
    if plan["inputs"].get("variants"):
        variants = read_csv(resolve_path(plan["inputs"]["variants"], base))
        reference_ids = set(variants.loc[variants["is_reference"].astype(str).str.lower() == "true", "variant_id"])
    is_reference = rows["variant_id"].isin(reference_ids)
    rows["filter_passed"] = True
    rows["filter_failed_reasons"] = ""
    for rule in plan.get("filters", []):
        column = f"{rule['method']}__{rule['score_name']}"
        passed = rows[column].notna() & OPS[rule["op"]](rows[column], rule["value"])
        reason = f"{column} {rule['op']} {rule['value']}"
        rows.loc[~passed, "filter_failed_reasons"] += reason + "; "
        rows["filter_passed"] &= passed
    rows["filter_failed_reasons"] = rows["filter_failed_reasons"].str.rstrip("; ")
    columns = [f"{item['id']}__{item['score_name']}" for item in methods]
    rows["n_methods_ok"] = rows[columns].notna().sum(axis=1)
    rows["coverage"] = rows["n_methods_ok"]
    rows["n_methods_expected"] = len(methods)
    eligible = (rows["n_methods_ok"] == len(methods)) & rows["filter_passed"]
    rows["status"] = np.where(~rows["filter_passed"], "filtered", np.where(eligible, "ok", "incomplete"))
    rows["composite_score"] = np.nan
    rows["rank"] = np.nan
    for item, column in zip(methods, columns):
        rows[f"z__{column}"] = np.nan
        rows[f"contrib__{column}"] = np.nan
    zscore_warnings = []
    sample_size_warning = None
    for group_key, indices in rows[eligible].groupby(group, dropna=False, sort=False).groups.items():
        n_group = len(indices)
        if n_group == 1:
            sample_size_warning = "single_sequence"
            zscore_warnings.append(
                f"group {group_key}: only 1 eligible variant (single_sequence); Z-score fusion is degenerate (all 0.0). "
                "Only catapro-v2 (absolute estimate without intra-group centering gain) and esm (absolute NLL) "
                "have standalone meaning; other 5 methods measure relative changes vs WT."
            )
        elif 2 <= n_group < 5:
            if sample_size_warning != "single_sequence":
                sample_size_warning = "small_sample"
            zscore_warnings.append(
                f"group {group_key}: only {n_group} eligible variants (< 5); Z-score may be unstable/biased "
                "and catapro-v2 intra-group centering signal may be weak."
            )
        for item, column in zip(methods, columns):
            values = rows.loc[indices, column]
            std = values.std(ddof=settings.get("ddof", 0))
            if not (pd.notna(std) and std != 0):
                zscore_warnings.append(f"group {group_key}: {column} has zero std; z-score set to 0.0.")
                z = values * 0.0
            else:
                z = (values - values.mean()) / std
            rows.loc[indices, f"z__{column}"] = item["direction"] * z
            rows.loc[indices, f"contrib__{column}"] = item["weight"] / total * item["direction"] * z
        rows.loc[indices, "composite_score"] = rows.loc[indices, [f"contrib__{column}" for column in columns]].sum(axis=1)
        rows.loc[indices, "rank"] = rows.loc[indices, "composite_score"].rank(ascending=False, method="min")
    details = []
    for _, row in rows[eligible].iterrows():
        contributions = {column: float(row[f"contrib__{column}"]) for column in columns}
        positive = max(contributions, key=contributions.get)
        negative = min(contributions, key=contributions.get)
        details.append({**{key: row[key] for key in KEYS}, "composite_score": float(row["composite_score"]), "rank": int(row["rank"]), "largest_positive": {"method_score": positive, "value": contributions[positive]} if contributions[positive] > 0 else None, "largest_negative": {"method_score": negative, "value": contributions[negative]} if contributions[negative] < 0 else None, "conflicts": [column for column in columns if row[f"z__{column}"] <= -1 and row["composite_score"] > 0]})
    summary = {"mode": plan["mode"], "profile": plan.get("profile"), "sample_size_warning": sample_size_warning, "zscore_warnings": zscore_warnings, "effective_weights": {column: item["weight"] / total for item, column in zip(methods, columns)}, "missing_counts": {column: int(rows[column].isna().sum()) for column in columns}, "top_candidates": [item for item in details if item["rank"] == 1], "candidates": details}
    summary["wt_baseline"] = [
            {**{key: row[key] for key in KEYS},
             "composite_score": float(row["composite_score"]) if pd.notna(row["composite_score"]) else None,
             "rank": int(row["rank"]) if pd.notna(row["rank"]) else None}
            for _, row in rows[is_reference].iterrows()
        ]
    summary["ranked_count"] = int(eligible.sum())
    summary["excluded_count"] = int((~eligible).sum())
    names = {"esm": "ESM", "esm-if1": "ESM-IF1", "foldx": "FoldX", "ligandmpnn": "LigandMPNN", "pssm": "PSSM_delta", "pythia": "Pythia"}
    def display(method, score):
        return f"CataPro-v2_{score}" if method == "catapro-v2" else names[method]

    selected_order = sorted(selected, key=lambda pair: display(*pair))
    method_order = sorted(((item["id"], item["score_name"]) for item in methods), key=lambda pair: display(*pair))
    raw = [f"{method}__{score}" for method, score in method_order]
    all_raw = [f"{method}__{score}" for method, score in selected_order]
    rename = {f"{method}__{score}": display(method, score) for method, score in selected_order}
    rename.update({f"z__{col}": f"z_{rename[col]}" for col in raw})
    rename.update({f"contrib__{col}": f"contrib_{rename[col]}" for col in raw})
    ranked_columns = KEYS + raw + [f"z__{col}" for col in raw] + [f"contrib__{col}" for col in raw] + ["composite_score"]
    excluded_columns = KEYS + all_raw + ["status", "filter_passed", "filter_failed_reasons", "n_methods_ok", "n_methods_expected"]
    out = Path(out_dir)
    ranked = rows.loc[eligible, ranked_columns].sort_values("composite_score", ascending=False, kind="mergesort")
    atomic_write_csv(out / "ranked.csv", ranked.rename(columns=rename))
    atomic_write_csv(out / "excluded.csv", rows.loc[~eligible, excluded_columns].rename(columns=rename))
    atomic_write_json(out / "summary.json", summary)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--plan", required=True)
    parser.add_argument("--scores", required=True)
    parser.add_argument("--out-dir", required=True)
    args = parser.parse_args()
    try:
        fuse(args.plan, args.scores, args.out_dir)
    except (ValueError, OSError, KeyError, TypeError) as exc:
        print(str(exc), file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
