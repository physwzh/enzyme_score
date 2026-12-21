import argparse
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common.constants import SCORES_LONG_COLUMNS, STATUSES
from common.io_utils import atomic_write_csv, atomic_write_json, read_csv
from common.plan_utils import load_plan, validate_plan_structure


KEYS = ["variant_id", "target_id", "substrate_id"]


def merge(plan_path, scores_dir, out_dir):
    plan, _ = load_plan(plan_path)
    errors, _ = validate_plan_structure(plan)
    if errors:
        raise ValueError("; ".join(errors))
    root, out = Path(scores_dir).resolve(), Path(out_dir).resolve()
    files = sorted(path for path in root.rglob("*scores_long.csv") if path.is_file() and (path.name == "scores_long.csv" or path.name.endswith(".scores_long.csv")) and not path.resolve().is_relative_to(out))
    if not files:
        raise ValueError(f"No score files found under {root}")
    frames = []
    for path in files:
        frame = read_csv(path)
        missing = set(SCORES_LONG_COLUMNS) - set(frame.columns)
        if missing:
            raise ValueError(f"{path}: missing columns: {', '.join(sorted(missing))}")
        if not frame["status"].isin(STATUSES).all():
            raise ValueError(f"{path}: invalid status")
        frames.append(frame[SCORES_LONG_COLUMNS])
    data = pd.concat(frames, ignore_index=True).drop_duplicates()
    candidates = plan["selection"].get("candidate_ids", [])
    if candidates:
        data = data[data["variant_id"].isin(candidates)]
    key = KEYS + ["method", "score_name"]
    conflicts = data.groupby(key, dropna=False)["raw_score"].nunique(dropna=False)
    if (conflicts > 1).any():
        raise ValueError(f"conflicting duplicate score keys: {conflicts[conflicts > 1].index.tolist()}")
    ok = data[data["status"] == "ok"].copy()
    ok["column"] = ok["method"] + "__" + ok["score_name"]
    wide = data[KEYS].drop_duplicates()
    if not ok.empty:
        values = ok.drop_duplicates(KEYS + ["column"]).pivot(index=KEYS, columns="column", values="raw_score").reset_index()
        wide = wide.merge(values, on=KEYS, how="left")
    counts = data.groupby(["method", "status"]).size().reset_index(name="count").to_dict("records")
    atomic_write_csv(out / "scores_long.csv", data)
    atomic_write_csv(out / "scores_wide.csv", wide)
    atomic_write_json(out / "merge_summary.json", {"rows": len(data), "counts": counts})


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--plan", required=True)
    parser.add_argument("--scores-dir", required=True)
    parser.add_argument("--out-dir", required=True)
    args = parser.parse_args()
    try:
        merge(args.plan, args.scores_dir, args.out_dir)
    except (ValueError, OSError, KeyError) as exc:
        print(str(exc), file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
