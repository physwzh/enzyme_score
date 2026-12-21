import argparse
import csv
import re
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from common.io_utils import resolve_path
from common.backend_utils import resolve_env_executable
from common.method_utils import add_row, finish, initialize, required_backend

METHOD = "esm-if1"
SCORE = "esmif1_dll"


def parse_dll(output):
    text = Path(output).read_text(encoding="utf-8") if Path(str(output)).is_file() else str(output)
    match = re.search(r"(?:esmif1_dll|delta(?:_ll)?|LL\(mut\)\s*-\s*LL\(WT\))\s*[:=]\s*([-+0-9.eE]+)", text, re.I)
    if not match:
        raise ValueError("LL(mut) - LL(WT) value not found")
    return float(match.group(1))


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
        backend["script"] = backend.get("script") or str(Path(__file__).with_name("default_backend.py"))
        backend["weights"] = backend.get("weights") or "esm_if1_gvp4_t16_142M_UR50"
        required_backend(backend, ["python", "script", "weights"], args.dry_run)
        rows = []
        with tempfile.TemporaryDirectory() as tempdir:
            groups = {}
            default_script = Path(backend["script"]).resolve() == Path(__file__).with_name("default_backend.py").resolve()
            for variant in ctx["variants"].to_dict("records"):
                target = ctx["target_map"].get(variant.get("target_id"), {})
                pdb_val = target.get("protein_pdb", "") or target.get("complex_pdb", "")
                chain = target.get("chain_id", "")
                if not pdb_val or not chain:
                    add_row(rows, variant, METHOD, SCORE, status="missing", reason="missing_pdb_or_chain_id", provenance=ctx["provenance"])
                    continue
                pdb = resolve_path(pdb_val, ctx["plan_dir"])
                if not pdb.is_file():
                    add_row(rows, variant, METHOD, SCORE, status="missing", reason="pdb_file_not_found", provenance=ctx["provenance"])
                    continue
                if args.dry_run:
                    add_row(rows, variant, METHOD, SCORE, status="skipped", reason="dry_run", provenance=ctx["provenance"])
                    continue
                if default_script:
                    groups.setdefault((str(pdb), chain), []).append(variant)
                    continue
                output = Path(tempdir) / f"{variant['variant_id']}.txt"
                command = [backend["python"], backend["script"], "--pdb", str(pdb), "--chain", chain, "--sequence", variant.get("sequence", ""), "--weights", backend["weights"], "--device", backend.get("device", "cpu"), "--output", str(output)]
                if backend.get("dir") and Path(backend["script"]) == Path(__file__).with_name("default_backend.py"):
                    command.extend(["--dir", backend["dir"]])
                subprocess.run(command, check=True, capture_output=True, text=True)
                value = parse_dll(output)
                add_row(rows, variant, METHOD, SCORE, value, "ok", "", ctx["provenance"])
            for index, ((pdb, chain), variants) in enumerate(groups.items()):
                input_path = Path(tempdir) / f"batch_{index}_input.csv"
                output_path = Path(tempdir) / f"batch_{index}_output.csv"
                with input_path.open("w", newline="", encoding="utf-8") as handle:
                    writer = csv.DictWriter(handle, fieldnames=["variant_id", "sequence"])
                    writer.writeheader()
                    writer.writerows({"variant_id": variant["variant_id"], "sequence": variant.get("sequence", "")} for variant in variants)
                command = [backend["python"], backend["script"], "--pdb", pdb, "--chain", chain,
                           "--input-csv", str(input_path), "--output-csv", str(output_path),
                           "--weights", backend["weights"], "--device", backend.get("device", "cpu")]
                if backend.get("dir"):
                    command.extend(["--dir", backend["dir"]])
                subprocess.run(command, check=True, capture_output=True, text=True)
                with output_path.open(newline="", encoding="utf-8") as handle:
                    values = {row["variant_id"]: float(row[SCORE]) for row in csv.DictReader(handle)}
                for variant in variants:
                    add_row(rows, variant, METHOD, SCORE, values[variant["variant_id"]], "ok", "", ctx["provenance"])
        finish(args.out_dir, ctx, rows, args.dry_run, {k: backend.get(k) for k in ("python", "script", "weights", "device")})
        return 0
    except Exception as exc:
        print(f"{METHOD}: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
