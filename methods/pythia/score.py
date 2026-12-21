import argparse
import os
import shutil
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from common.io_utils import resolve_path
from common.backend_utils import resolve_env_executable
from common.method_utils import add_row, finish, initialize, required_backend

METHOD = "pythia"
SCORE = "pythia_score"


def read_pythia_mask(path):
    terms = {}
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            fields = line.split()
            if len(fields) >= 2:
                try:
                    terms[fields[0]] = float(fields[1])
                except ValueError:
                    continue
    return terms


def mutation_terms(mutation_text):
    if not (mutation_text or "").strip():
        return []
    return [item for item in re.split(r"[,;\s]+", mutation_text.strip()) if item]


def sum_terms(terms, mutation_text):
    muts = mutation_terms(mutation_text)
    if not muts:
        return 0.0, ""
    if any(mut not in terms for mut in muts):
        return None, "missing_pythia_term"
    return sum(terms[mut] for mut in muts), ""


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
        required_backend(backend, ["binary" if backend.get("binary") else "python"], args.dry_run)
        rows = []
        for variant in ctx["variants"].to_dict("records"):
            target_id = variant.get("target_id", "")
            target = ctx["target_map"].get(target_id, {})
            pdb_value = target.get("protein_pdb", "") or target.get("complex_pdb", "")
            if not pdb_value:
                add_row(rows, variant, METHOD, SCORE, status="missing", reason="missing_pdb", provenance=ctx["provenance"])
                continue
            pdb = resolve_path(pdb_value, ctx["plan_dir"])
            if not pdb.is_file():
                add_row(rows, variant, METHOD, SCORE, status="missing", reason="pdb_file_not_found", provenance=ctx["provenance"])
                continue
            if args.dry_run:
                add_row(rows, variant, METHOD, SCORE, status="skipped", reason="dry_run", provenance=ctx["provenance"])
                continue
            path = Path(args.out_dir) / "masks" / f"{target_id}_pred_mask.txt"
            if not path.is_file():
                path.parent.mkdir(parents=True, exist_ok=True)
                work_pdb = path.parent / f"{target_id}.pdb"
                shutil.copyfile(pdb, work_pdb)
                command = [backend["binary"]] if backend.get("binary") else [backend["python"], "-m", "pythia.masked_ddg_scan"]
                command.extend(["--pdb_filename", str(work_pdb), "--device", backend.get("device", "cpu")])
                env = os.environ.copy()
                if backend.get("dir") and not backend.get("binary"):
                    env["PYTHONPATH"] = os.pathsep.join(filter(None, [str(Path(backend["dir"]).resolve()), env.get("PYTHONPATH", "")]))
                subprocess.run(command, check=True, capture_output=True, text=True, env=env)
            terms = read_pythia_mask(path)
            value, reason = sum_terms(terms, variant.get("mutations", ""))
            add_row(rows, variant, METHOD, SCORE, value if value is not None else "", "ok" if value is not None else "missing", reason, ctx["provenance"])
        finish(args.out_dir, ctx, rows, args.dry_run, {k: backend.get(k) for k in ("binary", "python", "dir", "device")})
        return 0
    except Exception as exc:
        print(f"{METHOD}: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
