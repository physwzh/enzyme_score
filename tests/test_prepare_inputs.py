import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "prepare_inputs.py"


class PrepareTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        self.addCleanup(self.temp.cleanup)

    def run_prepare(self, rows, *args, index=False):
        source = self.root / "input.csv"
        pd.DataFrame(rows, columns=["Enzyme_id", "type", "sequence", "smiles"]).to_csv(source, index=index)
        out = self.root / "out"
        result = subprocess.run([sys.executable, str(SCRIPT), "--input", str(source), "--out-dir", str(out), *args], capture_output=True, text=True)
        return result, out, json.loads((out / "prepare_report.json").read_text())

    def pdb(self, sequence, ligand=False):
        names = {"A": "ALA", "G": "GLY", "V": "VAL", "S": "SER"}
        path = self.root / "test.pdb"
        lines = [f"ATOM   {i:4d}  CA  {names[aa]} A{i + 9:4d}    {0.0:8.3f}{0.0:8.3f}{0.0:8.3f}{1.0:6.2f}{20.0:6.2f}           C\n" for i, aa in enumerate(sequence, 1)]
        if ligand:
            lines.append("HETATM   50  C1  LIG B 100       0.000   0.000   0.000  1.00 20.00           C\n")
        path.write_text("".join(lines) + "END\n")
        return path

    def test_groups_and_mutations(self):
        rows = [("e1", "WT", "AAGG", "C"), ("e1", "mut", "AVGS", "C"), ("e2", "wt", "AAGG", "N"), ("e2", "mut", "AVGG", "N")]
        for index in (False, True):
            result, out, report = self.run_prepare(rows, "--methods", "catapro-v2,esm", index=index)
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            variants = pd.read_csv(out / "variants.csv", keep_default_na=False)
            self.assertEqual(variants.inference_group_id.nunique(), 2)
            self.assertEqual(variants.iloc[1].mutations, "A2V,G4S")
            check = subprocess.run([sys.executable, str(ROOT / "scripts" / "validate.py"), "--plan", str(out / "plan.json")], capture_output=True, text=True)
            self.assertEqual(check.returncode, 0, check.stdout)

    def test_missing_wt(self):
        result, _, report = self.run_prepare([("e", "mut", "AAGG", "C")])
        self.assertEqual(result.returncode, 1)
        self.assertIn("missing a WT", report["errors"][0])

    def test_structure_mapping_and_ligand(self):
        result, out, report = self.run_prepare([("e", "WT", "AAGG", "C")], "--structure", str(self.pdb("AAGG", True)), "--methods", "ligandmpnn")
        self.assertEqual(result.returncode, 0, result.stdout)
        self.assertTrue(report["groups"][0]["structure_wt_match"])
        self.assertEqual(pd.read_csv(out / "residue_map.csv").iloc[0].pdb_residue_id, 10)
        target = pd.read_csv(out / "targets.csv").iloc[0]
        self.assertNotEqual(target.protein_pdb, target.complex_pdb)
        self.assertNotIn("HETATM", (out / target.protein_pdb).read_text())
        self.assertIn("HETATM", Path(target.complex_pdb).read_text())

    def test_nonstandard_and_altloc_interference(self):
        for kind in ("mse", "altloc"):
            path = self.pdb("AAGG")
            lines = path.read_text().splitlines(keepends=True)
            if kind == "mse":
                lines[0] = "HETATM" + lines[0][6:17] + "MSE" + lines[0][20:]
            else:
                line = lines[0]
                lines[0:1] = [line[:16] + alt + line[17:] for alt in ("A", "B")]
            path.write_text("".join(lines))
            _, _, report = self.run_prepare([("e", "WT", "AAGG", "C")], "--structure", str(path), "--methods", "foldx")
            self.assertFalse(report["groups"][0]["structure_wt_match"])
            self.assertIn("non-standard residue / altLoc", " ".join(report["warnings"]))

    def test_missing_residue_and_ligand(self):
        result, _, report = self.run_prepare([("e", "WT", "AAGG", "C")], "--structure", str(self.pdb("AGG")), "--methods", "ligandmpnn")
        self.assertEqual(result.returncode, 0)
        self.assertFalse(report["groups"][0]["structure_wt_match"])
        text = " ".join(report["warnings"])
        for item in ("missing residues", "no non-water ligand", "enzyme + substrate", "AlphaFold3", "Boltz-2", "OpenDDE", "Protenix"):
            self.assertIn(item, text)

    def test_missing_structure_strict(self):
        for strict in (False, True):
            result, _, report = self.run_prepare([("e", "WT", "AAGG", "C")], "--methods", "foldx", *(["--strict-structure"] if strict else []))
            self.assertEqual(result.returncode, int(strict))
            text = " ".join(report["errors"] + report["warnings"])
            for item in ("AlphaFold3", "Boltz-2", "OpenDDE", "Protenix"):
                self.assertIn(item, text)


if __name__ == "__main__":
    unittest.main()
