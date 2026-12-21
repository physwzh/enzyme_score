import argparse
import shutil
import re
import subprocess
import sys
import tempfile
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from common.io_utils import resolve_path
from common.method_utils import add_row, finish, initialize, required_backend

METHOD = "foldx"
SCORE = "foldx_energy"


def read_foldx_average(path, expected_rows=None):
    with open(path, encoding="utf-8") as handle:
        lines = [line.strip() for line in handle if line.strip()]
    if not lines:
        raise ValueError("empty FoldX average file")
    header_index = next((i for i, line in enumerate(lines) if "total energy" in line.lower()), None)
    if header_index is None:
        raise ValueError("total energy column not found")
    header = re.split(r"\s+", lines[header_index].lstrip("#"))
    energy_col = next((i for i, field in enumerate(header) if field.lower() in ("total_energy", "total-energy")), None)
    if energy_col is None:
        energy_col = next((i for i in range(len(header) - 1) if header[i].lower() == "total" and header[i + 1].lower() == "energy"), None)
        if energy_col is None:
            raise ValueError("total energy column not found")
        header = header[:energy_col] + ["total_energy"] + header[energy_col + 2:]
    values = []
    for line in lines[header_index + 1:]:
        fields = re.split(r"\s+", line.lstrip("#"))
        if len(fields) <= energy_col:
            continue
        try:
            values.append(float(fields[energy_col]))
        except ValueError:
            continue
    if expected_rows is not None and len(values) != expected_rows:
        raise ValueError(f"FoldX row count mismatch: expected {expected_rows}, found {len(values)}")
    return values


def mutation_to_foldx(text, chain):
    output = []
    for token in re.split(r"[,;\s]+", (text or "").strip()):
        match = re.fullmatch(r"([A-Z])([0-9]+)([A-Z])", token)
        if match:
            wt, pos, alt = match.groups()
            output.append(f"{wt}{chain}{pos}{alt}")
    return output


def mapped_mutation_to_foldx(text, chain, residue_map):
    output = []
    for token in re.split(r"[,;\s]+", (text or "").strip()):
        match = re.fullmatch(r"([A-Z])([0-9]+)([A-Z])", token)
        if not match:
            continue
        wt, position, alt = match.groups()
        pdb_position = residue_map.get(int(position), position)
        output.append(f"{wt}{chain}{pdb_position}{alt}")
    return output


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
        if backend.get("binary") and not backend.get("rotabase"):
            binary = shutil.which(backend["binary"]) or backend["binary"]
            backend["rotabase"] = str(Path(binary).parent / "rotabase.txt")
        required_backend(backend, ["binary"], args.dry_run)
        number = int(ctx["params"].get("number_of_runs", 3 if ctx["plan"].get("mode") == "reproduce" else 1))
        rows = []
        residue_maps = {}
        residue_file = ctx["plan"].get("inputs", {}).get("residue_map")
        if residue_file:
            residue_frame = pd.read_csv(resolve_path(residue_file, ctx["plan_dir"]), dtype=str, keep_default_na=False)
            for target_id, subset in residue_frame.groupby("target_id"):
                residue_maps[target_id] = {int(item["seq_pos"]): item["pdb_residue_id"] + item.get("insertion_code", "") for item in subset.to_dict("records") if item.get("seq_pos", "").isdigit()}
        groups = {}
        for variant in ctx["variants"].to_dict("records"):
            target_id = variant.get("target_id")
            target = ctx["target_map"].get(target_id, {})
            chain = target.get("chain_id", "")
            tokens = mapped_mutation_to_foldx(variant.get("mutations", ""), chain, residue_maps.get(target_id, {}))
            line = ",".join(tokens) + ";" if tokens else ""
            if not line:
                add_row(rows, variant, METHOD, SCORE, 0.0, "ok", "", ctx["provenance"])
            elif args.dry_run:
                add_row(rows, variant, METHOD, SCORE, status="skipped", reason="dry_run", provenance=ctx["provenance"])
            else:
                pdb_value = target.get("protein_pdb", "") or target.get("complex_pdb", "")
                if not pdb_value:
                    add_row(rows, variant, METHOD, SCORE, status="missing", reason="missing_pdb", provenance=ctx["provenance"])
                    continue
                pdb = resolve_path(pdb_value, ctx["plan_dir"])
                if not pdb.is_file():
                    add_row(rows, variant, METHOD, SCORE, status="missing", reason="pdb_file_not_found", provenance=ctx["provenance"])
                    continue
                groups.setdefault((target_id, pdb), []).append((variant, line))
        with tempfile.TemporaryDirectory() as tempdir:
            for index, ((target_id, pdb), entries) in enumerate(groups.items()):
                work = Path(tempdir) / str(index)
                work.mkdir()
                shutil.copy2(pdb, work / pdb.name)
                (work / "individual_list.txt").write_text("\n".join(line for _, line in entries) + "\n", encoding="utf-8")
                subprocess.run([backend["binary"], "--command=BuildModel", f"--pdb={pdb.name}", "--mutant-file=individual_list.txt", f"--rotabaseLocation={backend['rotabase']}", f"--numberOfRuns={number}"], cwd=work, check=True, capture_output=True, text=True)
                values = read_foldx_average(work / f"Average_{pdb.stem}.fxout", len(entries))
                for (variant, _), value in zip(entries, values):
                    add_row(rows, variant, METHOD, SCORE, value, "ok", "", ctx["provenance"])
        finish(args.out_dir, ctx, rows, args.dry_run, {"binary": backend.get("binary"), "number_of_runs": number})
        return 0
    except Exception as exc:
        print(f"{METHOD}: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
