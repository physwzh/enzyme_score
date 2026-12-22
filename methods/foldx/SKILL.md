# FoldX / FoldX

Evaluates mutations based on structural energy. Use with a protein PDB and mutation strings such as `A42V`; `foldx_energy` is lower-is-better (reproduce direction `-1`). Configure `binary`; `rotabase.txt` defaults to the same directory. `number_of_runs` comes from method params and defaults to 3 in reproduce mode.

CLI: `python3 methods/foldx/score.py --plan plan.json --config model_config.json --out-dir run/foldx [--dry-run]`. The runner writes `individual_list.txt` and reads the `total energy` column from `Average_complex.fxout`; row count must equal mutation-line count. Empty/WT mutations score 0. Missing structure is reported per variant; backend or output parsing failures exit non-zero. Dry-run records planned rows without running FoldX.
