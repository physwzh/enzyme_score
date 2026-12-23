import argparse
import math
import operator
import re
import sys
from collections import Counter
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common.constants import DIRECTIONS, SCORE_NAMES, SCORES_LONG_COLUMNS, STATUSES, SUPPORTED_METHODS, TARGET_COLUMNS, VARIANT_COLUMNS
from common.io_utils import atomic_write_csv, atomic_write_json, read_csv, resolve_path
from common.plan_utils import load_plan, validate_plan_structure
from scripts.generate_saturation import parse_positions


OPS = {'<': operator.lt, '<=': operator.le, '>': operator.gt, '>=': operator.ge, '==': operator.eq, '!=': operator.ne}


def parse_rule(text):
    match = re.fullmatch(r'\s*([\w-]+):([\w-]+)\s*(<=|>=|==|!=|<|>)\s*(\S+)\s*', text)
    if not match:
        raise ValueError(f'Invalid rule: {text}')
    method, score, op, value = match.groups()
    if method not in SUPPORTED_METHODS or score not in SCORE_NAMES[method]:
        raise ValueError(f'Invalid method or score: {text}')
    value = float(value)
    if not math.isfinite(value):
        raise ValueError('Rule value must be finite')
    return method, score, op, value


def is_reference(value):
    return str(value).strip().lower() in ('true', '1', 'yes')


def run(args):
    plan, base = load_plan(args.plan)
    errors, _ = validate_plan_structure(plan)
    if errors:
        raise ValueError('; '.join(errors))
    if args.reuse_scores and not args.scores:
        raise ValueError('--reuse-scores requires --scores')
    if args.methods is not None:
        methods = [x.strip() for x in args.methods.split(',') if x.strip()]
        if not methods or len(methods) != len(set(methods)) or set(methods) - set(SUPPORTED_METHODS):
            raise ValueError('Invalid methods')
    rules = [parse_rule(rule) for rule in args.rule]
    if rules and not args.scores:
        raise ValueError('Score rules require --scores')
    if args.exclude_nterm < 0 or args.exclude_cterm < 0:
        raise ValueError('Terminal exclusions must be non-negative')
    targets = read_csv(resolve_path(plan['inputs']['targets'], base))
    variants = read_csv(resolve_path(plan['inputs']['variants'], base))
    scores = []
    for path in args.scores or []:
        frame = read_csv(path)
        if set(SCORES_LONG_COLUMNS) - set(frame.columns) or not frame['status'].isin(STATUSES).all():
            raise ValueError(f'Invalid score columns or status: {path}')
        scores.append(frame[SCORES_LONG_COLUMNS])
    scores = pd.concat(scores, ignore_index=True).drop_duplicates() if scores else pd.DataFrame(columns=SCORES_LONG_COLUMNS)
    keys = ['variant_id', 'target_id', 'substrate_id', 'method', 'score_name']
    for _, group in scores.groupby(keys, sort=False, dropna=False):
        if group['raw_score'].nunique(dropna=False) > 1 or group['status'].nunique(dropna=False) > 1:
            raise ValueError('Conflicting scores for the same variant and score')
    lookup = {tuple(row[k] for k in keys): row for _, row in scores.iterrows()}
    site_rules = []
    if args.positions is not None:
        site_rules.append(('positions', args.positions))
    if args.exclude_positions is not None:
        site_rules.append(('exclude_positions', args.exclude_positions))
    if args.exclude_nterm:
        site_rules.append(('exclude_nterm', args.exclude_nterm))
    if args.exclude_cterm:
        site_rules.append(('exclude_cterm', args.exclude_cterm))
    warnings = []
    if not rules and not site_rules:
        warnings.append('No rules specified; prescreening is a pass-through.')
        print('Warning: ' + warnings[0], file=sys.stderr)
    report, summaries = [], []
    for (target, substrate), group in variants.groupby(['target_id', 'substrate_id'], sort=False, dropna=False):
        wt = group[group.is_reference.map(is_reference)]
        if wt.empty or wt.sequence.nunique() != 1:
            raise ValueError(f'Group {target}/{substrate} needs a unique WT sequence')
        length = len(wt.iloc[0].sequence)
        if args.exclude_nterm > length or args.exclude_cterm > length or args.exclude_nterm + args.exclude_cterm >= length:
            raise ValueError(f'Terminal exclusions eliminate WT sequence of length {length}')
        included = parse_positions(args.positions, length) if args.positions is not None else set()
        excluded = parse_positions(args.exclude_positions, length) if args.exclude_positions is not None else set()
        counts = {name: Counter() for name in args.rule + [x[0] for x in site_rules]}
        statuses = Counter()
        for _, variant in group.iterrows():
            item = {key: variant[key] for key in ['variant_id', 'target_id', 'substrate_id', 'mutations', 'is_reference']}
            outcomes = {}
            if not is_reference(variant.is_reference):
                for label, (method, score, op, value) in zip(args.rule, rules):
                    row = lookup.get((variant.variant_id, target, substrate, method, score))
                    raw = row['raw_score'] if row is not None else ''
                    item[f'{method}__{score}'] = raw
                    outcome = 'missing'
                    if row is not None and row['status'] == 'error':
                        outcome = 'error'
                    elif row is not None and row['status'] == 'ok':
                        try:
                            number = float(raw)
                            if math.isfinite(number):
                                outcome = 'pass' if OPS[op](number, value) else 'fail'
                        except ValueError:
                            pass
                    outcomes[label] = outcome
                tokens = variant.mutations.split(',') if variant.mutations else []
                matches = [re.fullmatch(r'[A-Za-z](\d+)[A-Za-z]', token.strip()) for token in tokens]
                positions = [int(m.group(1)) for m in matches if m]
                valid = bool(tokens) and len(positions) == len(tokens) and all(1 <= p <= length for p in positions)
                for name, value in site_rules:
                    outcome = 'missing'
                    if valid:
                        passed = {'positions': lambda: all(p in included for p in positions), 'exclude_positions': lambda: all(p not in excluded for p in positions), 'exclude_nterm': lambda: all(p > value for p in positions), 'exclude_cterm': lambda: all(p <= length - value for p in positions)}[name]()
                        outcome = 'pass' if passed else 'fail'
                    outcomes[name] = outcome
                for label, outcome in outcomes.items():
                    item[f'rule__{label}'] = outcome
                    counts[label][outcome] += 1
                status = next((name for outcome, name in [('fail', 'failed'), ('error', 'error'), ('missing', 'missing')] if outcome in outcomes.values()), 'passed')
            else:
                status = 'wt_reference'
            item['prescreen_status'] = status
            for outcome, field in [('fail', 'failed_rules'), ('missing', 'missing_rules'), ('error', 'error_rules')]:
                item[field] = '; '.join(name for name, result in outcomes.items() if result == outcome)
            item['reason'] = '; '.join(f'{name}: {result}' for name, result in outcomes.items() if result != 'pass')
            statuses[status] += 1
            report.append(item)
        summaries.append(dict(target_id=target, substrate_id=substrate, n_wt=statuses['wt_reference'], n_initial_variants=len(group) - statuses['wt_reference'], n_passed=statuses['passed'], n_failed=statuses['failed'], n_missing=statuses['missing'], n_error=statuses['error'], n_formal_total=statuses['wt_reference'] + statuses['passed'], per_rule_counts={k: {s: v[s] for s in ('pass', 'fail', 'missing', 'error')} for k, v in counts.items()}))
    out = Path(args.out_dir).resolve()
    result = pd.DataFrame(report).fillna('')
    formal_ids = set(result.loc[result.prescreen_status.isin(['wt_reference', 'passed']), 'variant_id'])
    for col in ['reference_fasta', 'protein_pdb', 'complex_pdb', 'msa_path', 'pssm_path']:
        targets[col] = targets[col].map(lambda value: str(resolve_path(value, base)) if value else '')
    formal = variants[variants.variant_id.isin(formal_ids)][VARIANT_COLUMNS].copy()
    target_output = targets[TARGET_COLUMNS].copy()
    residue_output = None
    inputs = {'targets': 'targets.csv', 'variants': 'variants.csv'}
    if 'residue_map' in plan['inputs']:
        residue_output = read_csv(resolve_path(plan['inputs']['residue_map'], base))
        inputs['residue_map'] = 'residue_map.csv'
    plan['inputs'] = inputs
    if plan['selection'].get('candidate_ids'):
        plan['selection']['candidate_ids'] = [x for x in plan['selection']['candidate_ids'] if x in formal_ids]
    if args.methods is not None:
        methods = [x.strip() for x in args.methods.split(',') if x.strip()]
        if not methods or len(methods) != len(set(methods)) or set(methods) - set(SUPPORTED_METHODS):
            raise ValueError('Invalid methods')
        existing = {x['id']: x for x in plan['methods']}
        plan['methods'] = [existing.get(m, dict(id=m, weight=1.0, direction=DIRECTIONS[m])) for m in methods]
    plan['prescreen'] = {'summary': 'prescreen_summary.json'}
    errors, _ = validate_plan_structure(plan)
    if errors:
        raise ValueError('; '.join(errors))
    if 'profile' in plan and (base / plan['profile']).is_file():
        plan['profile'] = str((base / plan['profile']).resolve())
    fields = ['n_wt', 'n_initial_variants', 'n_passed', 'n_failed', 'n_missing', 'n_error', 'n_formal_total']
    totals = {field: sum(group[field] for group in summaries) for field in fields}
    totals['per_rule_counts'] = {name: {status: sum(group['per_rule_counts'][name][status] for group in summaries) for status in ('pass', 'fail', 'missing', 'error')} for name in args.rule + [x[0] for x in site_rules]}
    summary = dict(rules=args.rule + [f'{k}={v}' for k, v in site_rules], groups=summaries, totals=totals, zero_passing_groups=[{'target_id': g['target_id'], 'substrate_id': g['substrate_id']} for g in summaries if not g['n_passed']], catapro_inference_group_note='CataPro-v2 runs on the shrunk WT + passed inference group.', warnings=warnings)
    if args.reuse_scores and args.scores:
        formal_keys = set(map(tuple, formal[['variant_id', 'target_id', 'substrate_id']].values.tolist()))
        reused = scores[scores.apply(lambda row: (row['variant_id'], row['target_id'], row['substrate_id']) in formal_keys and row['status'] == 'ok', axis=1)][SCORES_LONG_COLUMNS]
        summary['reused_scores_path'] = 'reused_scores/scores_long.csv'
        summary['reused_scores_rows'] = len(reused)
    atomic_write_csv(out / 'targets.csv', target_output)
    atomic_write_csv(out / 'variants.csv', formal)
    atomic_write_csv(out / 'prescreen_report.csv', result)
    if residue_output is not None:
        atomic_write_csv(out / 'residue_map.csv', residue_output)
    if args.reuse_scores:
        atomic_write_csv(out / 'reused_scores' / 'scores_long.csv', reused)
    atomic_write_json(out / 'plan.json', plan)
    atomic_write_json(out / 'prescreen_summary.json', summary)
    print(f"Prescreened {totals['n_initial_variants']} variants; {totals['n_passed']} passed. Zero-passing groups: {summary['zero_passing_groups']}")


def main():
    parser = argparse.ArgumentParser(description='Prescreen variants before formal scoring.')
    parser.add_argument('--plan', required=True)
    parser.add_argument('--scores', action='append')
    parser.add_argument('--out-dir', required=True)
    parser.add_argument('--rule', action='append', default=[])
    parser.add_argument('--positions')
    parser.add_argument('--exclude-positions')
    parser.add_argument('--exclude-nterm', type=int, default=0)
    parser.add_argument('--exclude-cterm', type=int, default=0)
    parser.add_argument('--methods')
    parser.add_argument('--reuse-scores', action='store_true')
    try:
        run(parser.parse_args())
    except (ValueError, OSError, KeyError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == '__main__':
    sys.exit(main())
