import json
import sys
from collections import Counter
from pathlib import Path

import pandas as pd

from common.backend_utils import make_provenance_id
from common.constants import SCORES_LONG_COLUMNS
from common.io_utils import atomic_write_csv, atomic_write_json, read_csv, resolve_path
from common.plan_utils import load_backends_config, load_plan, validate_plan_structure


def initialize(method, args, score_names):
    plan, plan_dir = load_plan(args.plan)
    errors, _ = validate_plan_structure(plan)
    if errors:
        raise ValueError("invalid plan: " + "; ".join(errors))
    selected = [item for item in plan["methods"] if item.get("id") == method]
    if not selected:
        raise ValueError(f"method {method} is not listed in plan.methods")
    method_config = selected[0]
    params = method_config.get("params", {})
    backends = load_backends_config(args.config)
    if not isinstance(backends, dict):
        raise ValueError("backend config must be an object")
    backend = dict(backends.get("backends", backends).get(method, {}))
    backend["env"] = backend.get("env") or backends.get("default_env") or "enzyme_score"
    targets = read_csv(resolve_path(plan["inputs"]["targets"], plan_dir))
    variants = read_csv(resolve_path(plan["inputs"]["variants"], plan_dir))
    target_ids = set(plan.get("selection", {}).get("target_ids", []))
    candidates = set(plan.get("selection", {}).get("candidate_ids", []))
    if target_ids:
        targets = targets[targets.target_id.isin(target_ids)]
        variants = variants[variants.target_id.isin(target_ids)]
    if candidates and method != "catapro-v2":
        variants = variants[variants.variant_id.isin(candidates)]
    target_map = {row.target_id: row._asdict() for row in targets.itertuples(index=False)}
    provenance = make_provenance_id(method, {"params": params, "backend": backend})
    context = {"plan": plan, "plan_dir": plan_dir, "targets": targets, "variants": variants,
               "target_map": target_map, "params": params, "backend": backend,
               "provenance": provenance, "candidates": candidates, "score_names": score_names}
    return context


def add_row(rows, variant, method, score_name, value="", status="missing", reason="", provenance=""):
    rows.append({"variant_id": variant.get("variant_id", ""), "target_id": variant.get("target_id", ""),
                 "substrate_id": variant.get("substrate_id", ""), "method": method,
                 "score_name": score_name, "raw_score": value, "status": status,
                 "reason": reason, "provenance_id": provenance})


def finish(out_dir, context, rows, dry_run, backend_command=None):
    out_dir = Path(out_dir)
    frame = pd.DataFrame(rows, columns=SCORES_LONG_COLUMNS)
    atomic_write_csv(out_dir / "scores_long.csv", frame)
    counts = Counter(frame["status"].tolist()) if len(frame) else Counter()
    atomic_write_json(out_dir / "run_meta.json", {
        "method": context.get("method", ""), "provenance_id": context["provenance"],
        "dry_run": bool(dry_run), "counts_by_status": dict(counts),
        "backend_command": backend_command or {},
    })


def required_backend(backend, keys, dry_run):
    missing = [key for key in keys if not backend.get(key)]
    if missing and not dry_run:
        raise ValueError("missing backend config keys: " + ", ".join(missing))
    return missing


def run_main(method, score_names, scorer):
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--plan", required=True)
    parser.add_argument("--config", required=True)
    parser.add_argument("--out-dir", required=True)
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()
    try:
        context = initialize(method, args, score_names)
        context["method"] = method
        rows, command = scorer(context, args.dry_run)
        finish(args.out_dir, context, rows, args.dry_run, command)
        return 0
    except Exception as exc:
        print(f"{method}: {exc}", file=sys.stderr)
        return 1
