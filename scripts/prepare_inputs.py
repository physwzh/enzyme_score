import argparse
import os
import re
import sys
import tempfile
from collections import Counter
from difflib import SequenceMatcher
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common.constants import DIRECTIONS, RESIDUE_COLUMNS, SUPPORTED_METHODS, TARGET_COLUMNS, VARIANT_COLUMNS
from common.io_utils import atomic_write_csv, atomic_write_json, atomic_write_text, read_csv, resolve_path


STRUCTURE_METHODS = {"ligandmpnn", "foldx", "pythia", "esm-if1"}
RECOMMENDATION = ("Please provide a complete enzyme + substrate complex structure using "
                  "AlphaFold3, Boltz-2, OpenDDE, or Protenix.")
MISMATCH = ("Structure sequence does not match CSV WT sequence (missing residues or mismatches detected). "
            "Please replace the structure input. We recommend predicting a complete enzyme + substrate "
            "complex structure using AlphaFold3, Boltz-2, OpenDDE, or Protenix.")
AA = dict(zip(("ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE", "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL"), "ARNDCQEGHILKMFPSTWYV"))
AA["MSE"] = "M"


def safe_id(value):
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", value).strip("._-") or "item"


def pdb_chains(path):
    chains, seen = {}, set()
    ligand = False
    interference, altlocs, polymer_positions, hetero_positions = set(), {}, set(), set()
    first_model, in_model = False, True
    with open(path, encoding="utf-8", errors="replace") as handle:
        for line in handle:
            record = line[:6].strip()
            if record == "MODEL":
                if first_model:
                    break
                first_model, in_model = True, True
                continue
            if record == "ENDMDL" and first_model:
                break
            if not in_model or record not in ("ATOM", "HETATM"):
                continue
            name = line[17:20].strip().upper()
            if record == "HETATM" and name not in ("HOH", "WAT", "DOD"):
                ligand = True
            chain, number, insertion = line[21:22].strip(), line[22:26].strip(), line[26:27].strip()
            key = (chain, number, insertion)
            if record == "ATOM":
                polymer_positions.add(key)
                if name not in AA or name == "MSE":
                    interference.add(chain)
            if record == "HETATM" and name not in ("HOH", "WAT", "DOD"):
                hetero_positions.add(key)
                if name in ("MSE", "SEP", "TPO"):
                    interference.add(chain)
            alt = line[16:17].strip()
            if alt:
                altlocs.setdefault(key, set()).add(alt)
            if name not in AA or (record == "HETATM" and name != "MSE"):
                continue
            key = (chain, number, insertion)
            if number and key not in seen:
                seen.add(key)
                chains.setdefault(chain, []).append((number, insertion, AA[name]))
    for chain, number, insertion in hetero_positions:
        if number.lstrip("-").isdigit():
            positions = [int(pos) for c, pos, _ in polymer_positions if c == chain and pos.lstrip("-").isdigit()]
            if positions and min(positions) <= int(number) <= max(positions):
                interference.add(chain)
    interference.update(key[0] for key, locations in altlocs.items() if len(locations) > 1)
    return chains, ligand, interference


def convert_cif(source, destination):
    try:
        from Bio.PDB import MMCIFParser, PDBIO
    except ImportError as exc:
        raise ValueError("Converting CIF requires Biopython: pip install biopython (or provide a .pdb file).") from exc
    destination.parent.mkdir(parents=True, exist_ok=True)
    fd, temporary = tempfile.mkstemp(dir=destination.parent, prefix=".structure.", suffix=".pdb")
    os.close(fd)
    try:
        structure = MMCIFParser(QUIET=True).get_structure("structure", str(source))
        chains = list(structure.get_chains())
        used = {chain.id for chain in chains if len(chain.id) == 1}
        available = iter(c for c in "ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789abcdefghijklmnopqrstuvwxyz" if c not in used)
        remap = {}
        for chain in chains:
            if len(chain.id) > 1 and chain.id not in remap:
                try:
                    remap[chain.id] = next(available)
                except StopIteration as exc:
                    raise ValueError("Too many chains for PDB format") from exc
        for chain in chains:
            if chain.id in remap:
                chain.id = remap[chain.id]
        writer = PDBIO()
        writer.set_structure(structure)
        writer.save(temporary)
        os.replace(temporary, destination)
        return remap
    finally:
        if os.path.exists(temporary):
            os.unlink(temporary)


def group_value(group, column, fallback=""):
    values = list(dict.fromkeys(value for value in group.get(column, []) if value))
    if len(values) > 1:
        raise ValueError(f"Conflicting {column} values within group: {values}")
    return values[0] if values else fallback


def prepare(args):
    out = Path(args.out_dir).resolve()
    out.mkdir(parents=True, exist_ok=True)
    report = {"groups": [], "warnings": [], "errors": []}
    try:
        frame = read_csv(args.input)
        if "Enzyme_id" not in frame.columns:
            frame = pd.read_csv(args.input, index_col=0, dtype=str, keep_default_na=False, encoding="utf-8")
        required = {"Enzyme_id", "type", "sequence", "smiles"}
        missing = required - set(frame.columns)
        if missing:
            raise ValueError(f"Missing required columns: {', '.join(sorted(missing))}")
        frame = frame.map(lambda x: x.strip() if isinstance(x, str) else x) if hasattr(frame, "map") else frame.applymap(lambda x: x.strip() if isinstance(x, str) else x)
        frame["sequence"] = frame["sequence"].str.upper()
        if frame.empty or frame[list(required)].eq("").any().any():
            raise ValueError("Input must contain rows with nonempty Enzyme_id, type, sequence, and smiles.")
        methods = [item.strip() for item in args.methods.split(",") if item.strip()]
        if not methods or len(methods) != len(set(methods)) or set(methods) - set(SUPPORTED_METHODS):
            raise ValueError("Methods must be a nonempty, unique list of supported methods.")
        grouped = list(frame.groupby(["Enzyme_id", "smiles"], sort=False, dropna=False))
        for (enzyme, smiles), group in grouped:
            wt = group[group["type"].str.lower().isin(("wt", "wild", "wild_type"))]
            if wt.empty:
                raise ValueError(f"Group (Enzyme_id={enzyme!r}, smiles={smiles!r}) is missing a WT/wt row.")
            if wt["sequence"].nunique() != 1:
                raise ValueError(f"Group (Enzyme_id={enzyme!r}, smiles={smiles!r}) has an ambiguous WT sequence.")
        if args.structure and len(grouped) != 1:
            raise ValueError("--structure is only supported for a single target group; use structure_path per group.")
        counts = Counter(enzyme for (enzyme, _), _ in grouped)
        substrate_counts, used_targets = Counter(), set()
        targets, variants, residues = [], [], []
        input_base = Path(args.input).resolve().parent
        for (enzyme, smiles), group in grouped:
            substrate_counts[enzyme] += 1
            sub = f"sub{substrate_counts[enzyme]}"
            base = safe_id(enzyme) + (f"__{sub}" if counts[enzyme] > 1 else "")
            target = base
            suffix = 2
            while target in used_targets:
                target = f"{base}__{suffix}"
                suffix += 1
            used_targets.add(target)
            wt_rows = group[group["type"].str.lower().isin(("wt", "wild", "wild_type"))]
            wt = wt_rows.iloc[0]["sequence"]
            ids, used_ids = [], set()
            for _, row in group.iterrows():
                base_id = f"{target}__{safe_id(row['type'])}"
                variant_id, suffix = base_id, 2
                while variant_id in used_ids:
                    variant_id = f"{base_id}__{suffix}"
                    suffix += 1
                used_ids.add(variant_id)
                ids.append(variant_id)
            reference_id = ids[list(group.index).index(wt_rows.index[0])]
            info = {"target_id": target, "enzyme_id": enzyme, "smiles": smiles, "substrate_id": sub,
                    "wt_count": len(wt_rows), "structure_wt_match": None, "ligand_present": None, "warnings": [], "errors": []}
            report["groups"].append(info)
            for (_, row), variant_id in zip(group.iterrows(), ids):
                is_wt = row["type"].lower() in ("wt", "wild", "wild_type")
                mutations = ""
                if not is_wt and len(row["sequence"]) != len(wt):
                    info["warnings"].append(f"{variant_id}: sequence length differs from WT; possible indel, mutations left blank.")
                elif not is_wt:
                    mutations = ",".join(f"{a}{i}{b}" for i, (a, b) in enumerate(zip(wt, row["sequence"]), 1) if a != b)
                variants.append(dict(variant_id=variant_id, target_id=target, substrate_id=sub,
                                     inference_group_id=f"{enzyme}__{sub}", reference_id=reference_id,
                                     mutations=mutations, sequence=row["sequence"], is_reference=str(is_wt).lower()))
            fasta = f"fasta/{target}_wt.fasta"
            atomic_write_text(out / fasta, f">{target}\n{wt}\n")
            source_value = group_value(group, "structure_path", args.structure or "")
            chain = group_value(group, "chain_id", args.chain_id or "")
            target_row = dict(target_id=target, enzyme_id=enzyme, substrate_id=sub, smiles=smiles,
                              reference_fasta=fasta, protein_pdb="", complex_pdb="", chain_id=chain,
                              msa_path=group_value(group, "msa_path", args.msa_path or ""),
                              pssm_path=group_value(group, "pssm_path", args.pssm_path or ""))
            for key in ("msa_path", "pssm_path"):
                if target_row[key]:
                    target_row[key] = str(resolve_path(target_row[key], input_base if group_value(group, key) else Path.cwd()))
            source = resolve_path(source_value, input_base if group_value(group, "structure_path") else Path.cwd()) if source_value else None
            if source is None or not source.is_file():
                if set(methods) & STRUCTURE_METHODS:
                    message = f"{target}: structure file missing or not found. {RECOMMENDATION}"
                    info["errors" if args.strict_structure else "warnings"].append(message)
            else:
                try:
                    if source.suffix.lower() in (".cif", ".mmcif"):
                        pdb = out / "structures" / f"{target}.pdb"
                        remap = convert_cif(source, pdb)
                        info["chain_id_remap"] = remap
                        chain = remap.get(chain, chain)
                        pdb_value = str(pdb.relative_to(out))
                    elif source.suffix.lower() == ".pdb":
                        pdb, pdb_value = source, str(source)
                    else:
                        raise ValueError(f"Unsupported structure format: {source}")
                    chains, ligand, interference = pdb_chains(pdb)
                    info["ligand_present"] = ligand
                    if ligand:
                        clean = out / "structures" / f"{target}_protein.pdb"
                        clean.parent.mkdir(parents=True, exist_ok=True)
                        with pdb.open(encoding="utf-8", errors="replace") as handle:
                            atomic_write_text(clean, "".join(line for line in handle if line[:6].strip() in ("ATOM", "TER", "END")))
                        target_row["protein_pdb"] = str(clean.relative_to(out))
                    else:
                        target_row["protein_pdb"] = pdb_value
                    target_row["complex_pdb"] = pdb_value if ligand else ""
                    if "ligandmpnn" in methods and not ligand:
                        info["warnings"].append(f"{target}: no non-water ligand found. {RECOMMENDATION}")
                    if not chain and chains:
                        chain = max(chains, key=lambda c: (''.join(r[2] for r in chains[c]) == wt,
                                                           SequenceMatcher(None, wt, ''.join(r[2] for r in chains[c])).ratio()))
                    target_row["chain_id"] = chain
                    sequence = ''.join(r[2] for r in chains.get(chain, []))
                    matched = bool(sequence) and sequence == wt and chain not in interference
                    if chain in interference:
                        info["errors" if args.strict_structure else "warnings"].append(
                            f"{target}: chain {chain!r} has non-standard residue / altLoc interference. "
                            f"Replace it with a clean predicted complex (AlphaFold3, Boltz-2, OpenDDE, or Protenix).")
                    info["structure_wt_match"] = matched
                    info["chain_id"] = chain
                    if matched:
                        for pos, (number, insertion, aa) in enumerate(chains[chain], 1):
                            residues.append(dict(target_id=target, chain_id=chain, seq_pos=pos,
                                                 pdb_residue_id=number, insertion_code=insertion, wt_aa=aa))
                    else:
                        matcher = SequenceMatcher(None, wt, sequence, autojunk=False)
                        differences = [f"WT {i + 1}-{j}: {tag} (structure {k + 1}-{l})" for tag, i, j, k, l in matcher.get_opcodes() if tag != "equal"]
                        detail = f"{target}: chain {chain!r}, WT length {len(wt)}, structure length {len(sequence)}; missing residues or mismatches: {'; '.join(differences[:6])}. {MISMATCH}"
                        info["errors" if args.strict_structure else "warnings"].append(detail)
                except Exception as exc:
                    info["errors"].append(f"{target}: cannot process structure: {exc}")
            targets.append(target_row)
        for info in report["groups"]:
            report["warnings"].extend(info["warnings"])
            report["errors"].extend(info["errors"])
        atomic_write_csv(out / "targets.csv", pd.DataFrame(targets, columns=TARGET_COLUMNS))
        atomic_write_csv(out / "variants.csv", pd.DataFrame(variants, columns=VARIANT_COLUMNS))
        inputs = {"targets": "targets.csv", "variants": "variants.csv"}
        if residues:
            atomic_write_csv(out / "residue_map.csv", pd.DataFrame(residues, columns=RESIDUE_COLUMNS))
            inputs["residue_map"] = "residue_map.csv"
        plan_methods = [dict(id=method, weight=1.0 / len(methods), direction=DIRECTIONS[method]) for method in methods]
        for method in plan_methods:
            if method["id"] == "catapro-v2":
                method["score_name"] = {"kcat": "log10_kcat", "km": "log10_km", "kcat_km": "log10_kcat_km"}[args.endpoint]
        plan = dict(schema_version="1.0", intent="score", mode=args.mode, inputs=inputs, selection={}, methods=plan_methods,
                    fusion={"group_by": ["target_id", "substrate_id"], "ddof": 0, "missing_policy": "complete_case"})
        atomic_write_json(out / "plan.json", plan)
    except (ValueError, OSError, KeyError) as exc:
        report["errors"].append(str(exc))
    atomic_write_json(out / "prepare_report.json", report)
    print(f"Prepared {len(report['groups'])} group(s): {len(report['warnings'])} warning(s), {len(report['errors'])} error(s).")
    for message in report["warnings"] + report["errors"]:
        print(message)
    return int(bool(report["errors"]))


def main():
    parser = argparse.ArgumentParser(description="Prepare CataPro-v2 inputs and check structures.")
    parser.add_argument("--input", required=True)
    parser.add_argument("--out-dir", required=True)
    parser.add_argument("--structure")
    parser.add_argument("--chain-id")
    parser.add_argument("--methods", default=",".join(SUPPORTED_METHODS))
    parser.add_argument("--msa-path")
    parser.add_argument("--pssm-path")
    parser.add_argument("--mode", choices=("target", "reproduce"), default="target")
    parser.add_argument("--endpoint", choices=("kcat", "km", "kcat_km"), default="kcat_km")
    parser.add_argument("--strict-structure", action="store_true")
    return prepare(parser.parse_args())


if __name__ == "__main__":
    sys.exit(main())
