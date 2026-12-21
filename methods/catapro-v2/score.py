import argparse
import sys
import tempfile
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from common.io_utils import resolve_path
from common.backend_utils import resolve_env_executable
from common.method_utils import add_row, finish, initialize, required_backend

METHOD = "catapro-v2"
SCORES = ("log10_kcat", "log10_km", "log10_kcat_km")
PREDICTION_COLUMNS = {
    "log10_kcat": ("log10_kcat", "pred_log10[kcat(s^-1)]"),
    "log10_km": ("log10_km", "pred_log10[Km(M)]"),
    "log10_kcat_km": ("log10_kcat_km", "pred_log10[kcat/Km(s^-1 M^-1)]"),
}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--plan", required=True)
    parser.add_argument("--config", required=True)
    parser.add_argument("--out-dir", required=True)
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()
    try:
        ctx = initialize(METHOD, args, SCORES)
        ctx["method"] = METHOD
        backend = ctx["backend"]
        backend["python"] = resolve_env_executable(backend.get("env")) or backend.get("python")
        backend["_custom_inference"] = bool(backend.get("inference_script"))
        tool_dir = backend.get("dir")
        if not tool_dir and not backend["_custom_inference"]:
            tool_dir = Path(__file__).resolve().parent / "CataPro-v2"
        if tool_dir:
            backend["inference_script"] = backend.get("inference_script") or str(Path(tool_dir) / "inference" / "predict_v2.py")
            backend["model_dir"] = backend.get("model_dir") or backend.get("encoder_dir") or str(Path(tool_dir) / "models")
        backend["device"] = backend.get("device") or "cpu"
        required_backend(backend, ["python", "inference_script", "model_dir" if backend.get("model_dir") else "encoder_dir", "device"], args.dry_run)
        full_variants = pd.read_csv(resolve_path(ctx["plan"]["inputs"]["variants"], ctx["plan_dir"]), dtype=str, keep_default_na=False)
        targets = ctx["targets"].set_index("target_id").to_dict("index")
        target_ids = set(ctx["plan"].get("selection", {}).get("target_ids", []))
        if target_ids:
            full_variants = full_variants[full_variants.target_id.isin(target_ids)]
        candidates = ctx["candidates"]
        groups = full_variants.copy()
        groups["_group"] = groups["inference_group_id"].where(groups["inference_group_id"] != "", groups["variant_id"])
        rows = []
        with tempfile.TemporaryDirectory() as tmp:
            temp = Path(tmp)
            for group_id, group in groups.groupby("_group", sort=False):
                group_records = group.to_dict("records")
                for row in group_records:
                    row["smiles"] = targets.get(row.get("target_id"), {}).get("smiles", "")
                missing = any(not row.get("sequence") or not row.get("smiles") for row in group_records)
                if missing:
                    for variant in group_records:
                        if not candidates or variant["variant_id"] in candidates:
                            for score in SCORES:
                                add_row(rows, variant, METHOD, score, status="missing", reason="missing_smiles_or_sequence_in_inference_group", provenance=ctx["provenance"])
                    continue
                if args.dry_run:
                    for variant in group_records:
                        if not candidates or variant["variant_id"] in candidates:
                            for score in SCORES:
                                add_row(rows, variant, METHOD, score, status="skipped", reason="dry_run", provenance=ctx["provenance"])
                    continue
                input_csv = temp / f"{group_id}.csv"
                fasta = temp / f"{group_id}.fasta"
                output = temp / f"{group_id}_predictions.csv"
                native = bool(tool_dir and not ctx["backend"].get("_custom_inference"))
                if native:
                    input_rows = [{"Enzyme_id": str(group_id), "type": str(index), "sequence": row["sequence"], "smiles": row["smiles"]} for index, row in enumerate(group_records)]
                    pd.DataFrame(input_rows).to_csv(input_csv)
                else:
                    pd.DataFrame(group_records).drop(columns=["_group"], errors="ignore").to_csv(input_csv, index=False)
                fasta.write_text("".join(f">{row['variant_id']}\n{row['sequence']}\n" for row in group_records), encoding="utf-8")
                executable = backend.get("python", "python3")
                model_dir = backend.get("model_dir") or backend.get("encoder_dir")
                import subprocess
                if native:
                    command = [executable, backend["inference_script"], "-inp_fpath", str(input_csv), "-out_fpath", str(output), "-model_dpath", model_dir, "-device", backend["device"]]
                else:
                    command = [executable, backend["inference_script"], "--input-csv", str(input_csv), "--fasta", str(fasta), "--output-csv", str(output), "--model-dir", model_dir, "--device", backend["device"]]
                subprocess.run(command, check=True, capture_output=True, text=True)
                predictions = pd.read_csv(output, dtype=str, keep_default_na=False).to_dict("records")
                if native:
                    pred_map = {row["variant_id"]: pred for row, pred in zip(group_records, predictions)}
                else:
                    pred_map = {item.get("variant_id", item.get("id", "")): item for item in predictions}
                for variant in group_records:
                    if candidates and variant["variant_id"] not in candidates:
                        continue
                    pred = pred_map.get(variant["variant_id"], {})
                    for score, aliases in PREDICTION_COLUMNS.items():
                        value = next((pred[name] for name in aliases if name in pred and pred[name] != ""), None)
                        try:
                            number = float(value)
                            add_row(rows, variant, METHOD, score, number, "ok", "", ctx["provenance"])
                        except (TypeError, ValueError):
                            add_row(rows, variant, METHOD, score, status="missing", reason="prediction_missing", provenance=ctx["provenance"])
        finish(args.out_dir, ctx, rows, args.dry_run, {k: backend.get(k) for k in ("python", "inference_script", "model_dir", "encoder_dir", "device")})
        return 0
    except Exception as exc:
        print(f"{METHOD}: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
