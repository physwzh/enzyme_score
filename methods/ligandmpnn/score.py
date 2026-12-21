import argparse
import os
import re
import csv
import importlib.util
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from common.io_utils import resolve_path
from common.backend_utils import resolve_env_executable
from common.method_utils import add_row, finish, initialize, required_backend

METHOD = "ligandmpnn"
SCORE = "ligandmpnn_fitness"


def pdb_has_ligand(path):
    with open(path, encoding="utf-8", errors="replace") as handle:
        return any(line.startswith(("HETATM",)) and line[17:20].strip() not in {"HOH", "WAT"} for line in handle)


def parse_fitness(path):
    text = Path(path).read_text(encoding="utf-8")
    match = re.search(r"Fitness\s*=\s*([-+0-9.eE]+)", text)
    if not match:
        raise ValueError("Fitness value not found")
    return float(match.group(1))


def load_fitness_module(path):
    spec = importlib.util.spec_from_file_location("fitness_ligandmpnn", path)
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot load fitness module: {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)

    def load_cached_stats(path):
        stats = module.torch.load(path, map_location="cpu", weights_only=False)
        return stats["log_probs"][0], stats["probs"][0], stats["native_sequence"]

    module.load_stats = load_cached_stats
    return module


def format_mutations(text, chain, residue_map):
    tokens = [token for token in re.split(r"[,;\s]+", (text or "").strip()) if token]
    if not tokens or tokens == ["wt"] or tokens == ["WT"]:
        return "wt"
    formatted = []
    for token in tokens:
        if re.fullmatch(r"[^_\s]+_[A-Z]-?\d+[A-Za-z]?[A-Z]", token):
            formatted.append(token)
            continue
        match = re.fullmatch(r"([A-Z])(\d+)([A-Z])", token)
        if not match or not chain:
            raise ValueError(f"invalid mutation or missing chain: {token}")
        wt, position, alt = match.groups()
        formatted.append(f"{chain}_{wt}{residue_map.get(int(position), position)}{alt}")
    return ",".join(formatted)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--plan", required=True)
    parser.add_argument("--config", required=True)
    parser.add_argument("--out-dir", required=True)
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()
    try:
        ctx = initialize(METHOD, args, [SCORE])
        ctx["method"] = METHOD
        backend = ctx["backend"]
        backend["python"] = resolve_env_executable(backend.get("env")) or backend.get("python")
        bundled = False
        if backend.get("dir") and not backend.get("fitness_script"):
            custom = Path(backend["dir"]) / "fitness_ligandmpnn.py"
            bundled = not custom.is_file()
            backend["fitness_script"] = str(Path(__file__).with_name("fitness_ligandmpnn.py") if bundled else custom)
        required_backend(backend, ["python", "fitness_script"], args.dry_run)
        if not args.dry_run and backend.get("python") and Path(backend["python"]).is_file() and not os.path.samefile(backend["python"], sys.executable):
            os.execv(backend["python"], [backend["python"], str(Path(__file__).resolve()), *sys.argv[1:]])
        rows = []
        residue_maps = {}
        residue_file = ctx["plan"].get("inputs", {}).get("residue_map")
        if residue_file:
            with resolve_path(residue_file, ctx["plan_dir"]).open(newline="", encoding="utf-8") as handle:
                for item in csv.DictReader(handle):
                    if item.get("seq_pos", "").isdigit():
                        residue_maps.setdefault(item["target_id"], {})[int(item["seq_pos"])] = item["pdb_residue_id"] + item.get("insertion_code", "")
        scorer = None
        with tempfile.TemporaryDirectory() as tempdir:
            for variant in ctx["variants"].to_dict("records"):
                target = ctx["target_map"].get(variant.get("target_id"), {})
                pdb_value = target.get("complex_pdb", "")
                if not pdb_value:
                    add_row(rows, variant, METHOD, SCORE, status="missing", reason="missing_complex_pdb", provenance=ctx["provenance"])
                    continue
                pdb = resolve_path(pdb_value, ctx["plan_dir"])
                if not pdb.is_file() or not pdb_has_ligand(pdb):
                    add_row(rows, variant, METHOD, SCORE, status="skipped", reason="complex_pdb_missing_ligand", provenance=ctx["provenance"])
                    continue
                if args.dry_run:
                    add_row(rows, variant, METHOD, SCORE, status="skipped", reason="dry_run", provenance=ctx["provenance"])
                    continue
                out = Path(tempdir) / f"{variant['variant_id']}.fitness"
                if scorer is None:
                    scorer = load_fitness_module(backend["fitness_script"])
                target_id = variant.get("target_id", "")
                cache_dir = Path(backend["cache_dir"]) if backend.get("cache_dir") else Path(args.out_dir) / "cache" / target_id
                cache_dir.mkdir(parents=True, exist_ok=True)
                mutations = format_mutations(variant.get("mutations", ""), target.get("chain_id", ""), residue_maps.get(target_id, {}))
                options = {}
                if bundled:
                    options = {"score_script": str(Path(backend["dir"]) / "score.py"),
                               "checkpoint": str(Path(backend["dir"]) / "model_params" / "ligandmpnn_v_32_005_25.pt")}
                scorer.get_score(str(pdb), str(cache_dir), backend["python"], mutations, str(out), **options)
                value = parse_fitness(out)
                add_row(rows, variant, METHOD, SCORE, value, "ok", "", ctx["provenance"])
        finish(args.out_dir, ctx, rows, args.dry_run, {k: backend.get(k) for k in ("python", "fitness_script", "cache_dir")})
        return 0
    except Exception as exc:
        print(f"{METHOD}: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
