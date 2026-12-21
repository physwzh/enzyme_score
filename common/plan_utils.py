import json
import math
import os
from pathlib import Path

from common.constants import DIRECTIONS, SCORE_NAMES, SUPPORTED_INTENTS, SUPPORTED_METHODS, SUPPORTED_MODES


def load_plan(plan_path):
    path = Path(plan_path).resolve()
    with path.open(encoding="utf-8") as handle:
        return json.load(handle), path.parent


def load_profile(profile_name_or_path, skill_root):
    path = Path(profile_name_or_path)
    if not path.is_file():
        path = Path(skill_root) / "config" / "profiles" / (str(profile_name_or_path) if str(profile_name_or_path).endswith(".json") else f"{profile_name_or_path}.json")
    with path.open(encoding="utf-8") as handle:
        return json.load(handle)


def load_backends_config(config_path):
    def expand(value):
        if isinstance(value, str):
            return os.path.expandvars(value)
        if isinstance(value, list):
            return [expand(item) for item in value]
        if isinstance(value, dict):
            return {key: expand(item) for key, item in value.items()}
        return value
    with open(config_path, encoding="utf-8") as handle:
        return expand(json.load(handle))


def validate_plan_structure(plan):
    errors = []
    warnings = []
    if not isinstance(plan, dict):
        return ["plan must be an object"], warnings
    for key in ("schema_version", "intent", "mode", "inputs", "selection", "methods", "fusion"):
        if key not in plan:
            errors.append(f"missing required key: {key}")
    if not isinstance(plan.get("schema_version"), str) or not plan.get("schema_version"):
        errors.append("schema_version must be a non-empty string")
    if "profile" in plan and (not isinstance(plan["profile"], str) or not plan["profile"]):
        errors.append("profile must be a non-empty string")
    if plan.get("intent") not in SUPPORTED_INTENTS:
        errors.append("invalid intent")
    if plan.get("mode") not in SUPPORTED_MODES:
        errors.append("invalid mode")
    for key in ("inputs", "selection", "fusion"):
        if not isinstance(plan.get(key), dict):
            errors.append(f"{key} must be an object")
    inputs = plan.get("inputs", {})
    if isinstance(inputs, dict):
        for key in ("targets", "variants"):
            if not isinstance(inputs.get(key), str) or not inputs.get(key):
                errors.append(f"inputs.{key} must be a non-empty path")
        if "residue_map" in inputs and (not isinstance(inputs["residue_map"], str) or not inputs["residue_map"]):
            errors.append("inputs.residue_map must be a non-empty path")
    selection = plan.get("selection", {})
    if isinstance(selection, dict):
        for key in ("target_ids", "candidate_ids"):
            if key in selection and (not isinstance(selection[key], list) or any(not isinstance(item, str) for item in selection[key])):
                errors.append(f"selection.{key} must be a list of strings")
    methods = plan.get("methods")
    if not isinstance(methods, list):
        errors.append("methods must be a list")
        methods = []
    total = 0.0
    seen = set()
    for item in methods:
        if not isinstance(item, dict):
            errors.append("method entries must be objects")
            continue
        method = item.get("id")
        if method not in SUPPORTED_METHODS:
            errors.append(f"invalid method: {method}")
        if method in seen:
            errors.append(f"duplicate method: {method}")
        seen.add(method)
        if method in SCORE_NAMES and item.get("score_name", SCORE_NAMES[method][0]) not in SCORE_NAMES[method]:
            errors.append(f"invalid score_name for {method}")
        weight = item.get("weight", 1)
        if isinstance(weight, bool) or not isinstance(weight, (int, float)) or not math.isfinite(weight) or weight < 0:
            errors.append(f"invalid weight for {method}")
        else:
            total += weight
        if "direction" in item and (isinstance(item["direction"], bool) or item["direction"] not in (-1, 1)):
            errors.append(f"invalid direction for {method}")
        if plan.get("mode") == "reproduce" and method in DIRECTIONS and item.get("direction", DIRECTIONS[method]) != DIRECTIONS[method]:
            errors.append(f"reproduce direction is locked for {method}")
    if plan.get("mode") == "target" and methods and total <= 0:
        errors.append("target method weights must sum to a positive number")
    fusion = plan.get("fusion", {})
    if isinstance(fusion, dict):
        if fusion.get("missing_policy", "complete_case") != "complete_case":
            errors.append("unsupported missing_policy")
        ddof = fusion.get("ddof", 0)
        if isinstance(ddof, bool) or not isinstance(ddof, int) or ddof < 0:
            errors.append("fusion.ddof must be a non-negative integer")
        group = fusion.get("group_by", ["target_id", "substrate_id"])
        if not isinstance(group, list) or not group or any(not isinstance(x, str) or not x for x in group):
            errors.append("fusion.group_by must be a non-empty list of column names")
    filters = plan.get("filters", [])
    if not isinstance(filters, list):
        errors.append("filters must be a list")
    else:
        for item in filters:
            if not isinstance(item, dict) or item.get("method") not in SUPPORTED_METHODS or item.get("score_name") not in SCORE_NAMES.get(item.get("method"), ()) or item.get("op") not in ("<", "<=", ">", ">=", "==", "!=") or isinstance(item.get("value"), bool) or not isinstance(item.get("value"), (int, float)) or not math.isfinite(item["value"]):
                errors.append("invalid filter")
    return errors, warnings
