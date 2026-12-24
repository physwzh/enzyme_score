import json
import sys
import tempfile
import unittest
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))
from common.constants import SCORES_LONG_COLUMNS, TARGET_COLUMNS, VARIANT_COLUMNS
from fusion import fuse
from merge import merge
from validate import validate


class CoreTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        target = dict.fromkeys(TARGET_COLUMNS, "")
        target.update(target_id="t", substrate_id="s", smiles="C", complex_pdb="missing.pdb", chain_id="A", pssm_path="x")
        pd.DataFrame([target]).to_csv(self.root / "targets.csv", index=False)
        variants = []
        for name in ("a", "b", "c"):
            variant = dict.fromkeys(VARIANT_COLUMNS, "")
            variant.update(variant_id=name, target_id="t", substrate_id="s", sequence="AAA")
            variants.append(variant)
        pd.DataFrame(variants).to_csv(self.root / "variants.csv", index=False)
        self.plan = {"schema_version": "1", "intent": "score", "mode": "target", "inputs": {"targets": "targets.csv", "variants": "variants.csv"}, "selection": {}, "methods": [{"id": "esm"}, {"id": "foldx"}], "fusion": {}}
        self.write_plan()

    def tearDown(self):
        self.temp.cleanup()

    def write_plan(self):
        (self.root / "plan.json").write_text(json.dumps(self.plan), encoding="utf-8")

    def write_scores(self, rows):
        folder = self.root / "scores" / "method"
        folder.mkdir(parents=True, exist_ok=True)
        records = []
        for variant, method, score, value, status in rows:
            records.append([variant, "t", "s", method, score, value, status, "", "p"])
        pd.DataFrame(records, columns=SCORES_LONG_COLUMNS).to_csv(folder / "scores_long.csv", index=False)
        return folder / "scores_long.csv"

    def test_validation_gating_and_modes(self):
        self.plan["methods"] = [{"id": "esm"}, {"id": "ligandmpnn"}, {"id": "esm-if1"}]
        self.write_plan()
        report, code = validate(self.root / "plan.json")
        self.assertEqual(code, 0)
        self.assertTrue(report["warnings"])
        target = pd.read_csv(self.root / "targets.csv", keep_default_na=False)
        target["complex_pdb"] = ""
        target.to_csv(self.root / "targets.csv", index=False)
        report, code = validate(self.root / "plan.json")
        self.assertEqual(code, 0)
        self.assertEqual(len(report["blocked_methods"]), 2)
        self.plan["mode"] = "reproduce"
        self.write_plan()
        self.assertEqual(validate(self.root / "plan.json")[1], 1)

    def test_merge_duplicates_and_selection(self):
        rows = [("a", "esm", "esm2_nll", 2, "ok"), ("a", "esm", "esm2_nll", 2, "ok"), ("b", "esm", "esm2_nll", 1, "ok")]
        self.write_scores(rows)
        self.plan["selection"] = {"candidate_ids": ["a"]}
        self.write_plan()
        merge(self.root / "plan.json", self.root / "scores", self.root / "scores" / "merged")
        data = pd.read_csv(self.root / "scores" / "merged" / "scores_long.csv")
        self.assertEqual(len(data), 1)
        self.write_scores(rows + [("a", "esm", "esm2_nll", 9, "ok")])
        with self.assertRaises(ValueError):
            merge(self.root / "plan.json", self.root / "scores", self.root / "scores" / "merged")

    def test_target_fusion_filter_incomplete_and_zero_std(self):
        rows = [("a", "esm", "esm2_nll", 2, "ok"), ("a", "foldx", "foldx_energy", 1, "ok"), ("b", "esm", "esm2_nll", 1, "ok"), ("b", "foldx", "foldx_energy", 1, "ok"), ("c", "esm", "esm2_nll", 0, "ok"), ("c", "foldx", "foldx_energy", "", "missing")]
        score = self.write_scores(rows)
        self.plan["filters"] = [{"method": "foldx", "score_name": "foldx_energy", "op": "<=", "value": 2}]
        self.write_plan()
        fuse(self.root / "plan.json", score, self.root / "fusion")
        result = pd.read_csv(self.root / "fusion" / "ranked.csv").set_index("variant_id")
        self.assertEqual(list(result.index), ["b", "a"])
        self.assertEqual(result.loc["a", "z_FoldX"], 0)
        self.assertEqual(list(result.columns), ["target_id", "substrate_id", "ESM", "FoldX", "z_ESM", "z_FoldX", "contrib_ESM", "contrib_FoldX", "composite_score"])
        excluded = pd.read_csv(self.root / "fusion/excluded.csv").set_index("variant_id")
        self.assertEqual(excluded.loc["c", "status"], "filtered")
        self.assertEqual(list(excluded.columns), ["target_id", "substrate_id", "ESM", "FoldX", "status", "filter_passed", "filter_failed_reasons", "n_methods_ok", "n_methods_expected"])
        self.assertFalse(bool(excluded.loc["c", "filter_passed"]))
        self.assertIn("foldx__foldx_energy <= 2", excluded.loc["c", "filter_failed_reasons"])
        self.plan["filters"] = []
        self.write_plan()
        fuse(self.root / "plan.json", score, self.root / "fusion")
        excluded = pd.read_csv(self.root / "fusion/excluded.csv").set_index("variant_id")
        self.assertEqual(excluded.loc["c", "status"], "incomplete")
        self.assertEqual(int(excluded.loc["c", "n_methods_ok"]), 1)
        self.assertEqual(int(excluded.loc["c", "n_methods_expected"]), 2)

    def test_reproduce_profile(self):
        profile = json.loads((ROOT / "config/profiles/benchmark-bglb.json").read_text())
        self.plan.update(mode="reproduce", profile="benchmark-bglb", methods=[{"id": x["id"]} for x in profile["methods"]])
        self.write_plan()
        rows = []
        for item in profile["methods"]:
            for name, value in [("a", 1), ("b", 2)]:
                rows.append((name, item["id"], item["score_name"], value, "ok"))
        fuse(self.root / "plan.json", self.write_scores(rows), self.root / "fusion")
        result = pd.read_csv(self.root / "fusion" / "ranked.csv").set_index("variant_id")
        expected_methods = ["CataPro-v2_log10_kcat", "ESM", "ESM-IF1", "FoldX", "LigandMPNN", "PSSM_delta", "Pythia"]
        self.assertEqual(list(result.columns), ["target_id", "substrate_id"] + expected_methods + [f"z_{m}" for m in expected_methods] + [f"contrib_{m}" for m in expected_methods] + ["composite_score"])
        self.assertEqual(result.index[0], "a")
        self.assertEqual(profile["methods"][3]["params"]["number_of_runs"], 3)

    def test_sample_size_warnings(self):
        # Default setUp has 3 variants (< 5) -> small_sample warning
        report, code = validate(self.root / "plan.json")
        self.assertEqual(code, 0)
        self.assertTrue(any("< 5" in w for w in report["warnings"]))
        rows = [("a", "esm", "esm2_nll", 1.5, "ok"), ("a", "foldx", "foldx_energy", 0.5, "ok")]
        fuse(self.root / "plan.json", self.write_scores(rows), self.root / "fusion_single")
        summary = json.loads((self.root / "fusion_single" / "summary.json").read_text(encoding="utf-8"))
        self.assertEqual(summary["sample_size_warning"], "single_sequence")
        self.assertTrue(any("single_sequence" in w for w in summary["zscore_warnings"]))
        # Single variant in variants.csv -> validate single_sequence warning
        single = pd.read_csv(self.root / "variants.csv").iloc[:1]
        single.to_csv(self.root / "variants.csv", index=False)
        report, code = validate(self.root / "plan.json")
        self.assertEqual(code, 0)
        self.assertTrue(any("single_sequence" in w for w in report["warnings"]))

    def test_fusion_reference_participation(self):
        variants = pd.read_csv(self.root / "variants.csv", keep_default_na=False)
        variants.loc[0, "is_reference"] = "true"
        variants.to_csv(self.root / "variants.csv", index=False)
        self.plan["methods"] = [{"id": "esm"}]
        score = self.write_scores([(name, "esm", "esm2_nll", value, "ok") for name, value in (("a", 100), ("b", 1), ("c", 3))])
        self.write_plan()
        fuse(self.root / "plan.json", score, self.root / "fusion")
        result = pd.read_csv(self.root / "fusion/ranked.csv").set_index("variant_id")
        summary = json.loads((self.root / "fusion/summary.json").read_text())
        self.assertEqual(list(result.index), ["b", "c", "a"])
        self.assertAlmostEqual(result.loc["b", "z_ESM"], (104 / 3 - 1) / pd.Series([100, 1, 3]).std(ddof=0))
        self.assertEqual(summary["wt_baseline"][0]["variant_id"], "a")
        self.assertEqual((summary["ranked_count"], summary["excluded_count"]), (3, 0))
        self.assertTrue(pd.read_csv(self.root / "fusion/excluded.csv").empty)

    def test_backend_config_readiness(self):
        cfg_path = self.root / "model_config.json"
        cfg_path.write_text(
            json.dumps({"default_env": "enzyme_score_missing_test", "backends": {"esm": {}, "foldx": {"binary": "/no/such/foldx"}}}),
            encoding="utf-8",
        )
        report, code = validate(self.root / "plan.json", cfg_path)
        self.assertEqual(code, 0)
        self.assertFalse(report["backend_status"]["esm"]["ready"])
        self.assertTrue(report["backend_status"]["esm"]["python_env_missing"])
        self.assertIn("enzyme_score", report["backend_status"]["esm"]["recommendation"])
        self.assertFalse(report["backend_status"]["foldx"]["ready"])
        self.assertIsNotNone(report["user_action_required"])
        fake_bin = self.root / "foldx"
        fake_rota = self.root / "rotabase.txt"
        fake_bin.write_text("", encoding="utf-8")
        fake_rota.write_text("", encoding="utf-8")
        cfg_path.write_text(
            json.dumps({"default_env": sys.executable, "backends": {"esm": {"env": sys.executable}, "foldx": {"binary": str(fake_bin)}}}),
            encoding="utf-8",
        )
        report, code = validate(self.root / "plan.json", cfg_path)
        self.assertEqual(code, 0)
        self.assertTrue(report["backend_status"]["esm"]["ready"])
        self.assertTrue(report["backend_status"]["foldx"]["ready"])
        self.assertIsNone(report["user_action_required"])
        from scripts.validate import check_backends_readiness
        plan = {"methods": [{"id": name} for name in ("catapro-v2", "ligandmpnn", "esm-if1", "pssm")]}
        config = {"default_env": sys.executable, "backends": {
            "catapro-v2": {"dir": str(self.root)},
            "ligandmpnn": {"dir": str(self.root)},
            "esm-if1": {"dir": str(self.root)},
            "pssm": {},
        }}
        status, _, missing = check_backends_readiness(plan, config, pd.DataFrame({"pssm_path": [""]}))
        self.assertFalse(status["catapro-v2"]["ready"])
        for name in ("prot_t5_xl_uniref50", "molt5-base-smiles2caption"):
            directory = self.root / "models" / name
            directory.mkdir(parents=True)
            (directory / "config.json").write_text("{}")
        status, warnings, missing = check_backends_readiness(plan, config, pd.DataFrame({"pssm_path": [""]}))
        self.assertTrue(missing)
        self.assertTrue(any("get_model_params.sh" in warning for warning in warnings))
        weights = self.root / "model_params" / "ligandmpnn_v_32_005_25.pt"
        weights.parent.mkdir()
        weights.touch()
        status, _, missing = check_backends_readiness(plan, config, pd.DataFrame({"pssm_path": [""]}))
        self.assertFalse(missing)
        self.assertTrue(all(item["ready"] for item in status.values()))
        config["backends"]["ligandmpnn"]["dir"] = str(self.root / "absent")
        status, _, missing = check_backends_readiness(plan, config, pd.DataFrame({"pssm_path": [""]}))
        self.assertTrue(missing)
        self.assertFalse(status["ligandmpnn"]["ready"])


if __name__ == "__main__":
    unittest.main()
