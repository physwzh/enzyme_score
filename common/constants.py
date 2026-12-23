SUPPORTED_METHODS = ("catapro-v2", "esm", "ligandmpnn", "foldx", "pythia", "pssm", "esm-if1")
SUPPORTED_INTENTS = ("score", "add_scores", "rerank", "explain")
SUPPORTED_MODES = ("reproduce", "target")
DIRECTIONS = dict(zip(SUPPORTED_METHODS, (1, -1, -1, -1, -1, 1, 1)))
SCORE_NAMES = {
    "catapro-v2": ("log10_kcat_km", "log10_kcat", "log10_km"),
    "esm": ("esm2_nll",),
    "ligandmpnn": ("ligandmpnn_fitness",),
    "foldx": ("foldx_energy",),
    "pythia": ("pythia_score",),
    "pssm": ("pssm_delta",),
    "esm-if1": ("esmif1_dll",),
}
CATAPRO_SCORE_NAMES = SCORE_NAMES["catapro-v2"]
SCORES_LONG_COLUMNS = ["variant_id", "target_id", "substrate_id", "method", "score_name", "raw_score", "status", "reason", "provenance_id"]
STATUSES = ("ok", "missing", "skipped", "error")
TARGET_COLUMNS = ["target_id", "enzyme_id", "substrate_id", "smiles", "reference_fasta", "protein_pdb", "complex_pdb", "chain_id", "msa_path", "pssm_path"]
VARIANT_COLUMNS = ["variant_id", "target_id", "substrate_id", "inference_group_id", "reference_id", "mutations", "sequence", "is_reference"]
RESIDUE_COLUMNS = ["target_id", "chain_id", "seq_pos", "pdb_residue_id", "insertion_code", "wt_aa"]
