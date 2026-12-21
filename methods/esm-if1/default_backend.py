import argparse
import csv
import sys
from pathlib import Path


def score_sequences(pdb, chain, sequences, weights, device, directory=None):
    if directory:
        root = Path(directory).expanduser()
        for path in (root, root / "fair-esm"):
            sys.path.insert(0, str(path))
    import torch
    import esm
    import esm.inverse_folding
    from esm.inverse_folding import util

    model, alphabet = esm.pretrained.load_model_and_alphabet(weights)
    model = model.eval().to(device)
    structure = util.load_structure(pdb, chain)
    coords, reference = util.extract_coords_from_structure(structure)
    results = []
    with torch.no_grad():
        reference_ll, _ = util.score_sequence(model, alphabet, coords, reference)
        for sequence in sequences:
            if not sequence or sequence.upper() == "WT":
                sequence = reference
            if len(sequence) != len(reference):
                raise ValueError("variant sequence length differs from structure sequence")
            mutant_ll, _ = util.score_sequence(model, alphabet, coords, sequence)
            results.append(mutant_ll - reference_ll)
    return results


def score_sequence(pdb, chain, sequence, weights, device, directory=None):
    return score_sequences(pdb, chain, [sequence], weights, device, directory)[0]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--pdb", required=True)
    parser.add_argument("--chain", required=True)
    parser.add_argument("--sequence")
    parser.add_argument("--output")
    parser.add_argument("--input-csv")
    parser.add_argument("--output-csv")
    parser.add_argument("--weights", default="esm_if1_gvp4_t16_142M_UR50")
    parser.add_argument("--device", default="cpu")
    parser.add_argument("--dir")
    args = parser.parse_args()
    if args.input_csv and args.output_csv and args.sequence is None and not args.output:
        with open(args.input_csv, newline="", encoding="utf-8") as handle:
            rows = list(csv.DictReader(handle))
        values = score_sequences(args.pdb, args.chain, [row["sequence"] for row in rows], args.weights, args.device, args.dir)
        with open(args.output_csv, "w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=["variant_id", "esmif1_dll"])
            writer.writeheader()
            writer.writerows({"variant_id": row["variant_id"], "esmif1_dll": value} for row, value in zip(rows, values))
    elif args.sequence is not None and args.output and not args.input_csv and not args.output_csv:
        value = score_sequence(args.pdb, args.chain, args.sequence, args.weights, args.device, args.dir)
        Path(args.output).write_text(f"esmif1_dll = {value}\n", encoding="utf-8")
    else:
        parser.error("provide --sequence and --output, or --input-csv and --output-csv")


if __name__ == "__main__":
    main()
