"""Benchmark fitness wrapper for the upstream LigandMPNN scoring script."""

import hashlib
import re
import subprocess
from pathlib import Path

import numpy as np
import torch
from Bio.PDB import PDBParser


ALPHABET = "ACDEFGHIKLMNPQRSTVWYX"


def run_ligand_mpnn(pdb_path, out_folder, python, score_script, checkpoint, seed="111"):
    command = [
        python, score_script, "--pdb_path", pdb_path, "--model_type", "ligand_mpnn",
        "--verbose", "0", "--checkpoint_ligand_mpnn", checkpoint, "--seed", str(seed),
        "--out_folder", out_folder, "--batch_size", "1", "--single_aa_score", "1",
        "--use_sequence", "1", "--number_of_batches", "10",
    ]
    subprocess.run(command, check=True)


def load_stats(pt_file):
    stats = torch.load(pt_file, map_location="cpu", weights_only=False)
    return stats["log_probs"][0], stats["probs"][0], stats["native_sequence"]


def build_pdb_residue_mapping(pdb_path):
    structure = PDBParser(QUIET=True).get_structure("target", pdb_path)
    mapping = {}
    for chain in next(structure.get_models()):
        for residue in chain:
            hetero, number, insertion = residue.id
            if hetero != " ":
                continue
            mapping[(chain.id, f"{number}{insertion.strip()}")] = len(mapping)
    return mapping


def apply_mutations(sequence, mut_str, residue_to_index):
    result = sequence.clone() if hasattr(sequence, "clone") else np.array(sequence, copy=True)
    if not mut_str or mut_str.strip().lower() == "wt":
        return result
    for mutation in mut_str.split(","):
        match = re.fullmatch(r"([^_]+)_([A-Z])(-?\d+[A-Za-z]?)([A-Z])", mutation.strip())
        if not match:
            raise ValueError(f"invalid mutation: {mutation}")
        chain, wt, residue_id, alt = match.groups()
        index = residue_to_index[(chain, residue_id)]
        if ALPHABET[int(result[index])] != wt:
            raise ValueError(f"wild-type residue mismatch: {mutation}")
        result[index] = ALPHABET.index(alt)
    return result


def calc_fitness(S, probs):
    return float(np.mean(-np.log(np.array([probs[i, int(aa)].item() for i, aa in enumerate(S)]))))


def get_score(pdb_path, cache_dir, python, mut_str, score_file, score_script=None, checkpoint=None):
    if not score_script or not checkpoint:
        raise ValueError("score_script and checkpoint are required")
    digest = hashlib.sha256(Path(pdb_path).read_bytes()).hexdigest()
    cache = Path(cache_dir) / digest
    cache.mkdir(parents=True, exist_ok=True)
    files = sorted(cache.rglob("*.pt"))
    if not files:
        run_ligand_mpnn(pdb_path, str(cache), python, score_script, checkpoint)
        files = sorted(cache.rglob("*.pt"))
    if len(files) != 1:
        raise RuntimeError(f"expected one LigandMPNN output .pt file in {cache}, found {len(files)}")
    _, probs, sequence = load_stats(files[0])
    sequence = apply_mutations(sequence, mut_str, build_pdb_residue_mapping(pdb_path))
    fitness = calc_fitness(sequence, probs)
    Path(score_file).write_text(f"Fitness = {fitness:.6f}\n", encoding="utf-8")
