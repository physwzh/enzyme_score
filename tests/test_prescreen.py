import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]


class WorkflowTests(unittest.TestCase):
    def test_end_to_end(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            source = root / 'input.csv'
            pd.DataFrame([dict(Enzyme_id='E', type='WT', sequence='ACDEFGHIKL', smiles='C')]).to_csv(source, index=False)
            generated = root / 'generated.csv'
            report = root / 'generation.json'
            def call(script, *args):
                subprocess.run([sys.executable, str(ROOT / 'scripts' / script), *map(str, args)], check=True, capture_output=True, text=True)
            call('generate_saturation.py', '--input', source, '--output', generated, '--report', report)
            self.assertEqual(len(pd.read_csv(generated)), 191)
            call('prepare_inputs.py', '--input', generated, '--out-dir', root / 'prepared', '--methods', 'esm')
            call('prescreen.py', '--plan', root / 'prepared/plan.json', '--out-dir', root / 'formal', '--positions', '1')
            variants = pd.read_csv(root / 'formal/variants.csv')
            self.assertEqual(len(variants), 20)
            summary = json.loads((root / 'formal/prescreen_summary.json').read_text())
            self.assertEqual(summary['totals']['n_passed'], 19)
            call('validate.py', '--plan', root / 'formal/plan.json', '--no-check-files')


class SaturationTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.source = self.root / 'input.csv'
        self.output = self.root / 'output.csv'
        self.report = self.root / 'report.json'
        self.write([dict(Enzyme_id='E', type='WT', sequence='ACDEFGHIKL', smiles='C')])

    def write(self, rows, index=False):
        pd.DataFrame(rows).to_csv(self.source, index=index)

    def call(self, *args):
        return subprocess.run([sys.executable, str(ROOT / 'scripts/generate_saturation.py'), '--input', str(self.source), '--output', str(self.output), '--report', str(self.report), *args], capture_output=True, text=True)

    def test_full_and_preview(self):
        self.assertEqual(self.call().returncode, 0)
        frame = pd.read_csv(self.output)
        self.assertEqual(len(frame), 191)
        self.assertEqual(sum(frame.type.str.match('A1[A-Z]$')), 19)
        self.assertIn('A1C', frame.type.values)
        self.output.unlink()
        self.assertEqual(self.call('--preview-only').returncode, 0)
        self.assertFalse(self.output.exists())
        self.assertEqual(json.loads(self.report.read_text())['totals']['n_variants'], 190)

    def test_selection_and_exclusion(self):
        self.assertEqual(self.call('--positions', '1,2-4,3-4', '--exclude-positions', '2', '--exclude-nterm', '1', '--exclude-cterm', '1').returncode, 0)
        self.assertEqual(len(pd.read_csv(self.output)), 39)

    def test_invalid_inputs(self):
        for options in [('--positions', '0'), ('--positions', '5-2'), ('--positions', '11'), ('--exclude-nterm', '5', '--exclude-cterm', '5')]:
            with self.subTest(options=options):
                result = self.call(*options)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn('Error:', result.stderr)
                self.assertNotIn('Traceback', result.stderr)

    def test_nonstandard_and_groups(self):
        self.write([dict(Enzyme_id='E', type='WT', sequence='AX', smiles='C'), dict(Enzyme_id='E', type='A1C', sequence='CX', smiles='C'), dict(Enzyme_id='E', type='WT', sequence='AC', smiles='N')])
        self.assertEqual(self.call().returncode, 0)
        groups = json.loads(self.report.read_text())['groups']
        self.assertEqual(groups[0]['selected_positions_count'], 1)
        self.assertEqual(groups[0]['skipped_nonstandard_count'], 1)
        self.assertTrue(any('ignored' in x for x in groups[0]['warnings']))
        self.assertEqual(groups[1]['n_variants'], 38)

    def test_conflicting_metadata(self):
        self.write([dict(Enzyme_id='E', type='WT', sequence='AC', smiles='C', chain_id='A'), dict(Enzyme_id='E', type='A1C', sequence='CC', smiles='C', chain_id='B')])
        self.assertNotEqual(self.call().returncode, 0)


class PrescreenTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        source = self.root / 'source.csv'
        pd.DataFrame([dict(Enzyme_id='E', type='WT', sequence='ACD', smiles='C'), dict(Enzyme_id='E', type='A1C', sequence='CCD', smiles='C'), dict(Enzyme_id='E', type='C2A', sequence='AAD', smiles='C')]).to_csv(source, index=False)
        self.command('prepare_inputs.py', '--input', source, '--out-dir', self.root / 'prepared', '--methods', 'esm', check=True)
        self.plan = self.root / 'prepared/plan.json'
        self.variants = pd.read_csv(self.root / 'prepared/variants.csv', keep_default_na=False)
        self.out = self.root / 'formal'

    def command(self, script, *args, check=False):
        return subprocess.run([sys.executable, str(ROOT / 'scripts' / script), *map(str, args)], capture_output=True, text=True, check=check)

    def screen(self, *args):
        return self.command('prescreen.py', '--plan', self.plan, '--out-dir', self.out, *args)

    def scores(self, values, name='scores.csv'):
        rows = []
        for variant, raw, status in values:
            row = self.variants.iloc[variant]
            rows.append(dict(variant_id=row.variant_id, target_id=row.target_id, substrate_id=row.substrate_id, method='pythia', score_name='pythia_score', raw_score=raw, status=status, reason='', provenance_id='x'))
        path = self.root / name
        pd.DataFrame(rows).to_csv(path, index=False)
        return path

    def test_score_boundary_and_shrunk(self):
        path = self.scores([(1, 5, 'ok'), (2, 6, 'ok')])
        self.assertEqual(self.screen('--scores', path, '--rule', 'pythia:pythia_score<=5').returncode, 0)
        result = pd.read_csv(self.out / 'variants.csv', keep_default_na=False)
        pd.testing.assert_frame_equal(result, self.variants.iloc[:2].reset_index(drop=True))
        report = pd.read_csv(self.out / 'prescreen_report.csv')
        self.assertEqual(report.prescreen_status.tolist(), ['wt_reference', 'passed', 'failed'])

    def test_missing_error_and_reuse(self):
        path = self.scores([(1, '', 'skipped'), (2, '', 'error')])
        self.assertEqual(self.screen('--scores', path, '--rule', 'pythia:pythia_score<=5', '--reuse-scores').returncode, 0)
        report = pd.read_csv(self.out / 'prescreen_report.csv')
        self.assertEqual(report.prescreen_status.tolist(), ['wt_reference', 'missing', 'error'])
        summary = json.loads((self.out / 'prescreen_summary.json').read_text())
        self.assertEqual(summary['reused_scores_rows'], 0)
        self.assertEqual(len(summary['zero_passing_groups']), 1)

    def test_conflicts_and_validation(self):
        first = self.scores([(1, 5, 'ok')], 'first.csv')
        second = self.scores([(1, 6, 'ok')], 'second.csv')
        self.assertNotEqual(self.screen('--scores', first, '--scores', second).returncode, 0)
        self.assertNotEqual(self.screen('--methods', 'bad').returncode, 0)
        self.assertNotEqual(self.screen('--reuse-scores').returncode, 0)
        self.assertFalse(self.out.exists())

    def test_site_and_warning(self):
        self.assertEqual(self.screen('--positions', '1').returncode, 0)
        report = pd.read_csv(self.out / 'prescreen_report.csv')
        self.assertEqual(report.prescreen_status.tolist(), ['wt_reference', 'passed', 'failed'])
        self.assertEqual(self.screen().returncode, 0)
        self.assertTrue(json.loads((self.out / 'prescreen_summary.json').read_text())['warnings'])


if __name__ == '__main__':
    unittest.main()
