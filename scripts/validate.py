import argparse
import json
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common.backend_utils import resolve_env_executable
from common.constants import RESIDUE_COLUMNS, TARGET_COLUMNS, VARIANT_COLUMNS
from common.io_utils import atomic_write_json, read_csv, resolve_path
from common.plan_utils import load_backends_config, load_plan, validate_plan_structure


METHOD_BACKEND_SPEC = {
    "catapro-v2": {"env": True, "dir": True},
    "esm": {"env": True},
    "ligandmpnn": {"env": True, "dir": True},
    "foldx": {"binary": True},
    "pythia": {"binary_or_env": True},
    "pssm": {},
    "esm-if1": {"env": True, "dir": True},
}


def _path_exists(value):
    if not isinstance(value, str) or not value.strip():
        return False
    return Path(value).expanduser().is_file() or shutil.which(value) is not None


def check_backends_readiness(plan, backends_cfg, targets_df=None):
    default_env = (backends_cfg or {}).get("default_env") or "enzyme_score"
    backends = (backends_cfg or {}).get("backends", {})
    status, warnings = {}, []
    any_missing = False
    for method_config in plan["methods"]:
        method = method_config["id"]
        spec = METHOD_BACKEND_SPEC.get(method, {})
        cfg = backends.get(method, {})
        cfg = cfg if isinstance(cfg, dict) else {}
        missing_keys, missing_paths = [], []
        env = cfg.get("env") or default_env
        needs_env = spec.get("env") or (spec.get("binary_or_env") and not _path_exists(cfg.get("binary")))
        env_missing = bool(needs_env and not resolve_env_executable(env))
        if env_missing:
            missing_paths.append(f"env={env}")
        if spec.get("binary"):
            value = cfg.get("binary")
            if not value:
                missing_keys.append("binary")
            elif not _path_exists(value):
                missing_paths.append(f"binary={value}")
        needs_dir = spec.get("dir")
        if method == "pssm" and targets_df is not None and not targets_df.empty:
            needs_tools = "pssm_path" not in targets_df or targets_df["pssm_path"].fillna("").astype(str).str.strip().eq("").any()
            if needs_tools:
                tools_dir = Path(cfg.get("tools_dir") or Path(__file__).resolve().parents[1] / "methods" / "pssm" / "tools").expanduser()
                for key, filename in (("msa_covfilter", "MSA_CovFilter"), ("msa_to_pssm", "MSA_To_PSSM")):
                    value = cfg.get(key) or str(tools_dir / filename)
                    if not _path_exists(value):
                        missing_paths.append(f"{key}={value}")
        if needs_dir:
            key = "dir"
            value = cfg.get(key)
            if method == "catapro-v2" and not value:
                bundled_dir = Path(__file__).resolve().parents[1] / "methods" / "catapro-v2" / "CataPro-v2"
                if bundled_dir.is_dir():
                    value = str(bundled_dir)
            if not value:
                missing_keys.append(key)
            elif not Path(value).expanduser().is_dir():
                missing_paths.append(f"{key}={value}")
        if method == "pythia" and cfg.get("dir") and not Path(cfg["dir"]).expanduser().is_dir():
            missing_paths.append(f"dir={cfg['dir']}")
        if method == "ligandmpnn" and cfg.get("dir") and Path(cfg["dir"]).expanduser().is_dir():
            checkpoint = Path(cfg["dir"]).expanduser() / "model_params" / "ligandmpnn_v_32_005_25.pt"
            if not checkpoint.is_file():
                missing_paths.append(str(checkpoint))
        if method == "catapro-v2" and value and Path(value).expanduser().is_dir():
            model_dir = Path(cfg.get("model_dir") or cfg.get("encoder_dir") or Path(value).expanduser() / "models")
            for name in ("prot_t5_xl_uniref50", "molt5-base-smiles2caption"):
                path = model_dir / name
                if not path.is_dir() or not any(path.iterdir()):
                    missing_paths.append(str(path))
        ready = not missing_keys and not missing_paths
        recommendation = None
        if not ready:
            any_missing = True
            recommendation = (f"Missing config/paths (keys={missing_keys}, paths={missing_paths}). "
                              f"Use an existing environment or install dependencies in '{default_env}'.")
            if method == "ligandmpnn" and any("ligandmpnn_v_32_005_25.pt" in path for path in missing_paths):
                recommendation += " Run bash get_model_params.sh ./model_params inside the LigandMPNN directory."
            if method == "catapro-v2":
                recommendation += " Download ProtT5 and MolT5 into models/."
            warnings.append(f"{method} backend not ready: {recommendation}")
        status[method] = {"ready": ready, "missing_keys": missing_keys, "missing_paths": missing_paths,
                          "python_env_missing": env_missing, "recommendation": recommendation}
    return status, warnings, any_missing


def validate(plan_path, config_path=None, check_files=True):
    plan, base = load_plan(plan_path)
    errors, warnings = validate_plan_structure(plan)
    report = {
        "errors": errors,
        "warnings": warnings,
        "runnable_methods": [],
        "blocked_methods": [],
        "backend_status": {},
        "user_action_required": None,
    }
    if errors:
        return report, 1
    backends_cfg = None
    if config_path:
        cfg_candidate = Path(config_path).expanduser()
        resolved_cfg = cfg_candidate.resolve() if cfg_candidate.exists() else resolve_path(config_path, base)
        backends_cfg = load_backends_config(resolved_cfg)
    tables = {}
    for key, columns in (("targets", TARGET_COLUMNS), ("variants", VARIANT_COLUMNS), ("residue_map", RESIDUE_COLUMNS)):
        if key not in plan["inputs"]:
            continue
        try:
            table = read_csv(resolve_path(plan["inputs"][key], base))
            missing = sorted(set(columns) - set(table.columns))
            if missing:
                errors.append(f"{key} missing columns: {', '.join(missing)}")
            tables[key] = table
        except (ValueError, OSError) as exc:
            errors.append(str(exc))
    if errors:
        return report, 1
    targets = tables["targets"]
    variants = tables["variants"]
    ids = plan["selection"].get("target_ids", [])
    if ids:
        absent = set(ids) - set(targets["target_id"])
        if absent:
            errors.append(f"selected targets not found: {', '.join(sorted(absent))}")
        targets = targets[targets["target_id"].isin(ids)]
    if targets.empty:
        errors.append("no selected targets")
    if errors:
        return report, 1
    for _, target in targets.iterrows():
        tid = target["target_id"]
        selected = variants[(variants["target_id"] == tid) & (variants["substrate_id"] == target["substrate_id"])]
        n_variants = len(selected)
        if n_variants == 1:
            warnings.append(
                f"{tid}: only 1 variant provided (single_sequence); Z-score fusion is meaningless. "
                "Only catapro-v2 (absolute estimate without intra-group centering gain) and esm (absolute NLL) "
                "have standalone meaning; other 5 methods measure relative changes vs WT."
            )
        elif 2 <= n_variants < 5:
            warnings.append(
                f"{tid}: only {n_variants} variants provided (< 5); Z-score variance may be unstable/biased "
                "and catapro-v2 intra-group centering signal may be weak. Consider adding more variants or target-site saturation."
            )
    for method_config in plan["methods"]:
        method = method_config["id"]
        reasons = []
        for _, target in targets.iterrows():
            tid = target["target_id"]
            selected = variants[(variants["target_id"] == tid) & (variants["substrate_id"] == target["substrate_id"])]
            if selected.empty:
                reasons.append(f"{tid}: no matching variants")
            if method == "catapro-v2":
                if not target["smiles"].strip():
                    reasons.append(f"{tid}: smiles required")
                if not target["reference_fasta"].strip() and not selected.empty and selected["sequence"].str.strip().eq("").any():
                    reasons.append(f"{tid}: sequence or reference_fasta required")
            if method == "esm" and not selected.empty and selected["sequence"].str.strip().eq("").any():
                reasons.append(f"{tid}: sequence required")
            if method == "pssm" and not (target["pssm_path"].strip() or target["msa_path"].strip()):
                backend = ((backends_cfg or {}).get("backends", {}).get("pssm", {}) or {})
                references = selected[selected["is_reference"].astype(str).str.lower().isin(("true", "1", "yes"))]
                has_reference = bool(target["reference_fasta"].strip()) or references["sequence"].str.strip().ne("").any()
                if backend.get("msa_source", "colabfold_api") == "colabfold_api" and has_reference:
                    warnings.append(f"{tid}: ColabFold API will be called online to generate an .a3m MSA")
                else:
                    reasons.append(f"{tid}: pssm_path, msa_path, or a WT reference for ColabFold API required")
            if method in ("ligandmpnn", "foldx", "pythia", "esm-if1"):
                paths = [target["complex_pdb"].strip()]
                if method != "ligandmpnn":
                    paths.append(target["protein_pdb"].strip())
                paths = [path for path in paths if path]
                if not paths:
                    reasons.append(f"{tid}: structure path required. Predict an enzyme + substrate complex structure using AlphaFold3, Boltz-2, OpenDDE, or Protenix.")
                elif check_files and not any(resolve_path(path, base).is_file() for path in paths):
                    warnings.append(f"{tid}: {method} structure file not found: {', '.join(paths)}")
            if method == "esm-if1" and not target["chain_id"].strip():
                warnings.append(f"{tid}: esm-if1 chain_id is blank")
        if reasons:
            report["blocked_methods"].append({"method": method, "reasons": reasons})
            if plan["mode"] == "reproduce":
                errors.extend(f"{method}: {reason}" for reason in reasons)
        else:
            report["runnable_methods"].append(method)
    if backends_cfg is not None:
        b_status, b_warnings, any_missing = check_backends_readiness(plan, backends_cfg, targets)
        report["backend_status"] = b_status
        warnings.extend(b_warnings)
        if any_missing:
            default_env = backends_cfg.get("default_env") or "enzyme_score"
            report["user_action_required"] = (
                f"One or more scoring backends or Python environments are missing. "
                f"Option 1: specify existing file/environment paths in config/model_config.json. "
                f"Option 2: ask the agent to install/configure missing tools (recommended conda env: '{default_env}')."
            )
    return report, int(bool(errors))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--plan", required=True)
    parser.add_argument("--config")
    parser.add_argument("--out")
    parser.add_argument("--check-files", action=argparse.BooleanOptionalAction, default=True)
    args = parser.parse_args()
    try:
        report, code = validate(args.plan, args.config, args.check_files)
    except (OSError, ValueError, TypeError) as exc:
        report, code = {"errors": [str(exc)], "warnings": [], "runnable_methods": [], "blocked_methods": []}, 1
    if args.out:
        atomic_write_json(args.out, report)
    print(json.dumps(report, ensure_ascii=False, indent=2))
    return code


if __name__ == "__main__":
    sys.exit(main())
