import argparse
import json
import re
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common.io_utils import atomic_write_csv, atomic_write_json, read_csv
from scripts.prepare_inputs import group_value


AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"


def parse_positions(value, length):
    if value is None:
        return set()
    result = set()
    for token in value.split(","):
        match = re.fullmatch(r"\s*(\d+)(?:\s*-\s*(\d+))?\s*", token)
        if not match:
            raise ValueError(f"Invalid position or range: {token!r}")
        start = int(match.group(1))
        end = int(match.group(2) or start)
        if start < 1 or end < start or end > length:
            raise ValueError(f"Position range {token!r} is invalid for WT length {length}")
        result.update(range(start, end + 1))
    return result


def generate(args):
    if not args.preview_only and not args.output:
        raise ValueError("--output is required unless --preview-only is set")
    if args.exclude_nterm < 0 or args.exclude_cterm < 0:
        raise ValueError("Terminal exclusions must be non-negative")
    frame = read_csv(args.input)
    if "Enzyme_id" not in frame.columns:
        frame = pd.read_csv(args.input, index_col=0, dtype=str, keep_default_na=False, encoding="utf-8")
    required = {"Enzyme_id", "type", "sequence", "smiles"}
    if required - set(frame.columns):
        raise ValueError(f"Missing required columns: {sorted(required - set(frame.columns))}")
    frame = frame.apply(lambda column: column.str.strip())
    frame["sequence"] = frame["sequence"].str.upper()
    if frame.empty or frame[list(required)].eq("").any().any():
        raise ValueError("Required fields must be nonempty")
    rows = []
    groups = []
    for (enzyme, smiles), group in frame.groupby(["Enzyme_id", "smiles"], sort=False, dropna=False):
        references = group[group["type"].str.lower().isin(("wt", "wild", "wild_type"))]
        if references.empty or references["sequence"].nunique() != 1:
            raise ValueError(f"Group {enzyme!r}, {smiles!r} needs one unique WT sequence")
        row = references.iloc[0].to_dict()
        for column in frame.columns:
            if column not in required:
                row[column] = group_value(group, column)
        wt = row["sequence"]
        if args.exclude_nterm > len(wt) or args.exclude_cterm > len(wt) or args.exclude_nterm + args.exclude_cterm >= len(wt):
            raise ValueError(f"Terminal exclusions eliminate WT sequence of length {len(wt)}")
        selected = parse_positions(args.positions, len(wt)) if args.positions is not None else set(range(1, len(wt) + 1))
        selected -= parse_positions(args.exclude_positions, len(wt))
        selected -= set(range(1, min(len(wt), args.exclude_nterm) + 1))
        selected -= set(range(max(1, len(wt) - args.exclude_cterm + 1), len(wt) + 1))
        nonstandard = [{"position": pos, "residue": wt[pos - 1]} for pos in sorted(selected) if wt[pos - 1] not in AMINO_ACIDS]
        warnings = []
        if len(group) > len(references):
            warnings.append("Non-WT input rows were ignored.")
        if nonstandard:
            warnings.append("Nonstandard residues were skipped.")
        if not selected:
            warnings.append("No positions selected.")
        rows.append(row)
        count = 0
        for pos in sorted(selected):
            aa = wt[pos - 1]
            if aa not in AMINO_ACIDS:
                continue
            for replacement in AMINO_ACIDS:
                if replacement == aa:
                    continue
                variant = row.copy()
                variant.update(type=f"{aa}{pos}{replacement}", sequence=wt[:pos - 1] + replacement + wt[pos:])
                rows.append(variant)
                count += 1
        groups.append(dict(enzyme_id=enzyme, smiles=smiles, wt_length=len(wt), selected_positions_count=len(selected) - len(nonstandard), skipped_nonstandard_count=len(nonstandard), nonstandard_positions=nonstandard, n_wt=1, n_variants=count, n_total=count + 1, warnings=warnings))
    totals = dict(n_groups=len(groups), n_wt=len(groups), n_variants=sum(g["n_variants"] for g in groups), n_total=len(rows))
    report = dict(groups=groups, totals=totals, selection=dict(positions=args.positions, exclude_positions=args.exclude_positions, exclude_nterm=args.exclude_nterm, exclude_cterm=args.exclude_cterm))
    if not args.preview_only:
        atomic_write_csv(args.output, pd.DataFrame(rows, columns=frame.columns))
    if args.report:
        atomic_write_json(args.report, report)
    print(json.dumps(report, indent=2))
    return report


def main():
    parser = argparse.ArgumentParser(description="Generate full-length single-point saturation variants.")
    parser.add_argument("--input", required=True)
    parser.add_argument("--output")
    parser.add_argument("--report")
    parser.add_argument("--positions")
    parser.add_argument("--exclude-positions")
    parser.add_argument("--exclude-nterm", type=int, default=0)
    parser.add_argument("--exclude-cterm", type=int, default=0)
    parser.add_argument("--preview-only", action="store_true")
    try:
        generate(parser.parse_args())
    except (ValueError, OSError, KeyError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
