import importlib.util
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))


def load_method(name):
    path = ROOT / "methods" / name / "score.py"
    spec = importlib.util.spec_from_file_location("method_" + name.replace("-", "_"), path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class MethodTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        self.make_inputs()

    def tearDown(self):
        self.temp.cleanup()

    def make_inputs(self):
        targets = pd.DataFrame([{"target_id": "t", "substrate_id": "s", "smiles": "C", "sequence": "", "protein_pdb": "", "complex_pdb": "", "chain_id": "A", "pssm_path": "", "msa_path": ""}])
        targets.to_csv(self.root / "targets.csv", index=False)
        variants = pd.DataFrame([
            {"variant_id": "v1", "target_id": "t", "substrate_id": "s", "inference_group_id": "g", "reference_id": "", "mutations": "A1V", "sequence": "AAA", "is_reference": "false"},
            {"variant_id": "v2", "target_id": "t", "substrate_id": "s", "inference_group_id": "g", "reference_id": "", "mutations": "A2V", "sequence": "AVA", "is_reference": "false"},
        ])
        variants.to_csv(self.root / "variants.csv", index=False)

    def write_plan(self, method, candidates=None, extra=None):
        plan = {"schema_version": "1", "intent": "score", "mode": "target", "inputs": {"targets": "targets.csv", "variants": "variants.csv"}, "selection": {"candidate_ids": candidates or []}, "methods": [{"id": method, **(extra or {})}], "fusion": {}}
        (self.root / "plan.json").write_text(json.dumps(plan), encoding="utf-8")
        (self.root / "model_config.json").write_text(json.dumps({"backends": {method: {}}}), encoding="utf-8")

    def test_esm_mlm_alignment(self):
        try:
            import torch
        except ImportError:
            self.skipTest("torch unavailable")
        module = load_method("esm")
        class Alphabet:
            def get_batch_converter(self):
                return lambda batch: (None, None, torch.tensor([[0, 1, 2, 3]]))
        class Model:
            def __call__(self, tokens, repr_layers):
                logits = torch.zeros((1, 4, 4))
                logits[0, 1, 1] = 4
                logits[0, 2, 2] = 6
                return {"logits": logits}
        expected = -(torch.log_softmax(torch.tensor([0., 4., 0., 0.]), 0)[1] + torch.log_softmax(torch.tensor([0., 0., 6., 0.]), 0)[2]) / 2
        self.assertAlmostEqual(module.esm_nll_with_model("AA", Model(), Alphabet(), "cpu"), expected.item())

    def test_esm_if1_batches_by_structure(self):
        module = load_method("esm-if1")
        pdb = self.root / "protein.pdb"
        pdb.write_text("END\n")
        variants = pd.read_csv(self.root / "variants.csv", keep_default_na=False)
        ctx = {"backend": {"python": sys.executable}, "variants": variants, "target_map": {"t": {"protein_pdb": str(pdb), "chain_id": "A"}}, "plan_dir": self.root, "provenance": "p"}
        def run(command, **kwargs):
            output = Path(command[command.index("--output-csv") + 1])
            output.write_text("variant_id,esmif1_dll\nv1,1\nv2,2\n")
        with patch.object(sys, "argv", ["score.py", "--plan", "x", "--config", "x", "--out-dir", str(self.root)]), patch.object(module, "initialize", return_value=ctx), patch.object(module, "finish") as finish, patch.object(module.subprocess, "run", side_effect=run) as invoke:
            self.assertEqual(module.main(), 0)
            self.assertEqual(invoke.call_count, 1)
            self.assertEqual(len(finish.call_args.args[2]), 2)

    def test_pssm_parser_and_delta(self):
        module = load_method("pssm")
        path = self.root / "matrix.txt"
        path.write_text("1 A " + " ".join(str(i) for i in range(20)) + " 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0\n", encoding="utf-8")
        matrix = module.parse_pssm_matrix(path)
        self.assertEqual(matrix[1]["R"], 1)
        self.assertEqual(module.score_one(matrix, "AAA", "A1R"), (1.0, ""))
        self.assertEqual(module.score_one(matrix, "AAA", "A1V"), (19.0, ""))

    def test_pssm_wt_validation_and_cached_conversion(self):
        module = load_method("pssm")
        matrix_text = "".join(f"{i} A " + " ".join(str(n) for n in range(20)) + "\n" for i in range(1, 4))
        matrix_path = self.root / "matrix.pssm"
        matrix_path.write_text(matrix_text, encoding="utf-8")
        matrix, wt = module.parse_pssm_with_wt(matrix_path)
        self.assertEqual(module.score_one(matrix, "VAA", "A1V", wt), (19.0, ""))
        self.assertEqual(module.score_one(matrix, "VAA", "R1V", wt), (None, "pssm_wt_mismatch"))
        variants = pd.DataFrame([
            {"variant_id": "v1", "target_id": "t", "sequence": "VAA", "mutations": "A1V"},
            {"variant_id": "v2", "target_id": "t", "sequence": "AVA", "mutations": "A2V"},
        ])
        references = pd.DataFrame([{"target_id": "t", "sequence": "AAA", "is_reference": "true"}])
        ctx = {"backend": {"tools_dir": "/tools"}, "variants": variants, "reference_variants": references,
               "target_map": {"t": {}}, "plan_dir": self.root, "out_dir": self.root / "out", "provenance": "p"}
        commands = []

        def fake_fetch(sequence, path, **kwargs):
            self.assertEqual(sequence, "AAA")
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(">101\nAAA\n", encoding="utf-8")

        def fake_run(command, **kwargs):
            commands.append(command)
            if command[0].endswith("MSA_To_PSSM"):
                Path(command[command.index("-o") + 1]).write_text(matrix_text, encoding="utf-8")

        with patch.object(module, "fetch_colabfold_a3m", side_effect=fake_fetch) as fetch, patch.object(module.subprocess, "run", side_effect=fake_run):
            rows, _ = module.scorer(ctx, False)
            self.assertEqual(fetch.call_count, 1)
            self.assertEqual([row["status"] for row in rows], ["ok", "ok"])
            self.assertEqual(len(commands), 2)
            self.assertEqual(commands[0], ["/tools/MSA_CovFilter", str(self.root / "out/msa/t.a3m"), commands[0][2], "80"])
            self.assertEqual(commands[1], ["/tools/MSA_To_PSSM", "-I", commands[0][2], "-o", commands[1][4], "-C", "8", "-c", "10000"])
            module.scorer(ctx, False)
            self.assertEqual(fetch.call_count, 1)
            self.assertEqual(len(commands), 2)

    def test_pythia_mask_sum_and_missing(self):
        module = load_method("pythia")
        path = self.root / "mask.txt"
        path.write_text("A1V 1.5\nA2V -0.5\n", encoding="utf-8")
        terms = module.read_pythia_mask(path)
        self.assertEqual(module.sum_terms(terms, ""), (0.0, ""))
        self.assertEqual(module.sum_terms(terms, "A1V,A2V"), (1.0, ""))
        self.assertEqual(module.sum_terms(terms, "A1V A3V"), (None, "missing_pythia_term"))

    def test_foldx_average_parser_and_count(self):
        module = load_method("foldx")
        self.assertEqual(",".join(module.mutation_to_foldx("A1V,A2V", "A")) + ";", "AA1V,AA2V;")
        path = self.root / "Average_complex.fxout"
        path.write_text("#Pdb total energy Backbone Hbond\n#x -12.5 1 2\n#y -8.25 1 2\n", encoding="utf-8")
        self.assertEqual(module.read_foldx_average(path, 2), [-12.5, -8.25])
        with self.assertRaises(ValueError):
            module.read_foldx_average(path, 1)

    def test_catapro_keeps_full_group_before_candidate_filter(self):
        module = load_method("catapro-v2")
        self.write_plan("catapro-v2", ["v1"])
        cfg = {"backends": {"catapro-v2": {"python": "python3", "inference_script": "fake.py", "model_dir": "model", "device": "cpu"}}}
        (self.root / "model_config.json").write_text(json.dumps(cfg), encoding="utf-8")
        target = pd.read_csv(self.root / "targets.csv")
        target.loc[0, "smiles"] = "CC"
        target.to_csv(self.root / "targets.csv", index=False)
        observed = []

        def fake_run(cmd, **kwargs):
            in_csv = Path(cmd[cmd.index("--input-csv") + 1])
            out_csv = Path(cmd[cmd.index("--output-csv") + 1])
            input_frame = pd.read_csv(in_csv)
            observed.extend(input_frame.variant_id.tolist())
            pd.DataFrame([{"variant_id": x, "log10_kcat": 1, "log10_km": 2, "log10_kcat_km": 3} for x in input_frame.variant_id]).to_csv(out_csv, index=False)
            return subprocess.CompletedProcess(cmd, 0, "", "")

        with patch.object(subprocess, "run", side_effect=fake_run):
            pass
        # The scorer imports subprocess locally, so patch that module attribute before running the CLI.
        with tempfile.TemporaryDirectory() as out_dir, patch("subprocess.run", side_effect=fake_run):
            old_argv = sys.argv
            try:
                sys.argv = ["score.py", "--plan", str(self.root / "plan.json"), "--config", str(self.root / "model_config.json"), "--out-dir", out_dir]
                self.assertEqual(module.main(), 0)
            finally:
                sys.argv = old_argv
            result = pd.read_csv(Path(out_dir) / "scores_long.csv")
            self.assertEqual(observed, ["v1", "v2"])
            self.assertEqual(set(result.variant_id), {"v1"})

    def test_structure_backend_invocations(self):
        pdb = self.root / "enzyme.pdb"
        pdb.write_text("HETATM           LIG\n", encoding="utf-8")
        targets = pd.read_csv(self.root / "targets.csv", keep_default_na=False)
        targets.loc[0, "complex_pdb"] = str(pdb)
        targets.to_csv(self.root / "targets.csv", index=False)
        for method in ("foldx", "pythia", "ligandmpnn"):
            with self.subTest(method=method):
                self.write_plan(method)
                config = {"backends": {method: {"binary": "/fake/executable", "python": sys.executable, "fitness_script": "/fake/fitness.py", "device": "cpu"}}}
                (self.root / "model_config.json").write_text(json.dumps(config), encoding="utf-8")
                module = load_method(method)
                commands = []

                def fake_run(command, **kwargs):
                    commands.append(command)
                    if method == "foldx":
                        self.assertIn("--pdb=enzyme.pdb", command)
                        self.assertTrue((kwargs["cwd"] / "enzyme.pdb").is_file())
                        (kwargs["cwd"] / "Average_enzyme.fxout").write_text("#Pdb total energy\nx -1\ny -2\n", encoding="utf-8")
                    else:
                        self.assertNotIn("--output", command)
                        work_pdb = Path(command[command.index("--pdb_filename") + 1])
                        self.assertTrue(work_pdb.is_file())
                        work_pdb.with_name(work_pdb.stem + "_pred_mask.txt").write_text("A1V 1.5\nA2V -0.5\n", encoding="utf-8")

                class Scorer:
                    def get_score(self, pdb_path, cache, python, mutations, output):
                        commands.append((pdb_path, cache, python, mutations, output))
                        Path(output).write_text("Fitness = 2.5\n", encoding="utf-8")

                out = self.root / ("out_" + method)
                argv = ["score.py", "--plan", str(self.root / "plan.json"), "--config", str(self.root / "model_config.json"), "--out-dir", str(out)]
                with patch.object(sys, "argv", argv), patch.object(subprocess, "run", side_effect=fake_run), patch.object(module, "resolve_env_executable", return_value=sys.executable, create=True):
                    if method == "ligandmpnn":
                        with patch.object(module, "load_fitness_module", return_value=Scorer()) as loader:
                            self.assertEqual(module.main(), 0)
                            loader.assert_called_once_with("/fake/fitness.py")
                    else:
                        self.assertEqual(module.main(), 0)
                frame = pd.read_csv(out / "scores_long.csv")
                self.assertEqual(list(frame.status), ["ok", "ok"])
                if method == "pythia":
                    self.assertEqual(len(commands), 1)
                    self.assertEqual(commands[0], ["/fake/executable", "--pdb_filename", str(out / "masks/t.pdb"), "--device", "cpu"])
                elif method == "ligandmpnn":
                    self.assertEqual([command[3] for command in commands], ["A_A1V", "A_A2V"])
                    self.assertEqual(commands[0][1], str(out / "cache/t"))
                    self.assertEqual(list(frame.raw_score), [2.5, 2.5])
                else:
                    self.assertEqual(list(frame.raw_score), [-1, -2])

    def test_ligandmpnn_bundled_fitness(self):
        try:
            import torch
            import Bio.PDB
        except ImportError:
            self.skipTest("torch or Biopython unavailable")
        import numpy as np
        adapter = load_method("ligandmpnn")
        module = adapter.load_fitness_module(ROOT / "methods/ligandmpnn/fitness_ligandmpnn.py")
        sequence = torch.tensor([module.ALPHABET.index("W"), module.ALPHABET.index("A")])
        mutated = module.apply_mutations(sequence, "A_W11F,A_A12BV", {("A", "11"): 0, ("A", "12B"): 1})
        self.assertEqual([module.ALPHABET[int(x)] for x in mutated], ["F", "V"])
        self.assertTrue(torch.equal(module.apply_mutations(sequence, "wt", {}), sequence))
        probs = torch.full((2, 21), 0.1)
        probs[0, module.ALPHABET.index("F")] = 0.5
        probs[1, module.ALPHABET.index("V")] = 0.25
        self.assertAlmostEqual(module.calc_fitness(mutated, probs), -np.log(0.5 * 0.25) / 2)
    def test_ligandmpnn_bundled_fallback(self):
        adapter = load_method("ligandmpnn")
        pdb = self.root / "enzyme.pdb"
        pdb.write_text("HETATM           LIG\n", encoding="utf-8")
        variants = pd.read_csv(self.root / "variants.csv", keep_default_na=False)
        ctx = {"backend": {"dir": str(self.root), "python": sys.executable}, "variants": variants,
               "target_map": {"t": {"complex_pdb": str(pdb), "chain_id": "A"}},
               "plan_dir": self.root, "plan": {"inputs": {}}, "provenance": "p"}
        class Scorer:
            def get_score(self, pdb_path, cache, python, mutations, output, **kwargs):
                self.kwargs = kwargs
                Path(output).write_text("Fitness = 2.5\n", encoding="utf-8")
        scorer = Scorer()
        with patch.object(sys, "argv", ["score.py", "--plan", "x", "--config", "x", "--out-dir", str(self.root / "out")]), patch.object(adapter, "initialize", return_value=ctx), patch.object(adapter, "resolve_env_executable", return_value=sys.executable), patch.object(adapter, "finish"), patch.object(adapter, "load_fitness_module", return_value=scorer) as loader:
            self.assertEqual(adapter.main(), 0)
        loader.assert_called_once_with(str(ROOT / "methods/ligandmpnn/fitness_ligandmpnn.py"))
        self.assertEqual(scorer.kwargs, {"score_script": str(self.root / "score.py"), "checkpoint": str(self.root / "model_params/ligandmpnn_v_32_005_25.pt")})

    def test_esm_if1_backend_help(self):
        path = ROOT / "methods/esm-if1/default_backend.py"
        result = subprocess.run([sys.executable, str(path), "--help"], capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("--weights", result.stdout)
        compile(path.read_text(encoding="utf-8"), str(path), "exec")

    def test_dry_run_all_method_scripts(self):
        for method in ("catapro-v2", "esm", "ligandmpnn", "foldx", "pythia", "pssm", "esm-if1"):
            with self.subTest(method=method):
                self.write_plan(method)
                out_dir = self.root / "out" / method
                script = ROOT / "methods" / method / "score.py"
                result = subprocess.run([sys.executable, str(script), "--plan", str(self.root / "plan.json"), "--config", str(self.root / "model_config.json"), "--out-dir", str(out_dir), "--dry-run"], capture_output=True, text=True)
                self.assertEqual(result.returncode, 0, result.stderr)
                frame = pd.read_csv(out_dir / "scores_long.csv")
                self.assertGreater(len(frame), 0)
                self.assertTrue(set(frame.status).issubset({"skipped", "missing"}))
                meta = json.loads((out_dir / "run_meta.json").read_text(encoding="utf-8"))
                self.assertTrue(meta["dry_run"])


if __name__ == "__main__":
    unittest.main()
