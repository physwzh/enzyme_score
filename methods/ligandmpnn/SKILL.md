# LigandMPNN / LigandMPNN

Evaluates sequence fitness in ligand-bound complexes. Use when ligand coordinates are available. Required inputs: variant sequence and target `complex_pdb` with non-water ligand `HETATM` records. Configure `env` and `dir`.

CLI: `python3 methods/ligandmpnn/score.py --plan plan.json --config model_config.json --out-dir run/ligandmpnn [--dry-run]`. Output `ligandmpnn_fitness` is read from `Fitness = <float>` and lower is better (reproduce direction `-1`). Missing complexes or ligand coordinates yield `missing`/`skipped` rows with reasons; backend failures exit non-zero. Dry-run does not invoke the fitness script.

Clone `dauparas/LigandMPNN`, then run `bash get_model_params.sh ./model_params` inside the repository to download weights. The fitness wrapper is bundled at `methods/ligandmpnn/fitness_ligandmpnn.py`; an existing custom wrapper in the configured directory remains supported.
