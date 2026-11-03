"""Regenerate regional summaries and optionally replay public synthetic clusters."""
from pathlib import Path
import argparse
import json
import sys
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / 'source'))
from regional_generator import summaries


def verify_summary(actual, expected, keys, columns):
    actual = actual.set_index(keys).sort_index()
    expected = expected.set_index(keys).sort_index()
    assert actual.index.equals(expected.index), 'Summary groups differ'
    for column in columns:
        np.testing.assert_allclose(actual[column], expected[column], rtol=2e-9,
                                   atol=2e-9, equal_nan=True, err_msg=column)


def run(output_dir, replay_cases, replay_units):
    output_dir.mkdir(parents=True, exist_ok=True)
    data = pd.read_csv(ROOT / 'aggregates/own_support_replicates.csv')
    expected = pd.read_csv(ROOT / 'aggregates/S_validation_all_metrics.csv')
    metrics = expected.metric.drop_duplicates().tolist()
    result = summaries(data, ['phase', 'scenario'], metrics)
    sums = data.groupby(['phase', 'scenario'], sort=False)[metrics].sum(min_count=1)
    result['sum'] = [sums.loc[(r.phase, r.scenario), r.metric] for r in result.itertuples()]
    result = result[expected.columns]
    verify_summary(result, expected, ['phase', 'scenario', 'metric'],
                   ['mean', 'sd', 'mcse', 'n_evaluable', 'n_total', 'sum'])
    result.to_csv(output_dir / 'own_support_summary.csv', index=False)

    common = pd.read_csv(ROOT / 'aggregates/regional_replicate_metrics.csv')
    common_expected = pd.read_csv(ROOT / 'aggregates/regional_performance_summary.csv')
    result = summaries(common, ['phase', 'scenario', 'method'],
                       common_expected.metric.drop_duplicates().tolist())
    verify_summary(result, common_expected, ['phase', 'scenario', 'method', 'metric'],
                   ['mean', 'sd', 'mcse', 'mc_low', 'mc_high', 'n_evaluable', 'n_total'])
    result.to_csv(output_dir / 'common_support_summary.csv', index=False)
    report = {'own_support_replicates': len(data), 'own_support_summary_rows': len(expected),
              'common_support_replicates': len(common), 'common_support_summary_rows': len(result),
              'summary_comparison': 'passed; atol=rtol=2e-9', 'synthetic_clusters_replayed': []}

    if replay_cases:
        from bin_stability_engine import cluster, checks, CASES
        report['synthetic_engine_checks'] = checks()
        for case in replay_cases:
            if not 0 <= case < len(CASES):
                raise ValueError('case must be between 0 and 41')
            archived = pd.read_csv(ROOT / f'aggregates/repeatability/case_{case:02d}_clusters.csv')
            units = sorted(archived.unit.unique())
            if replay_units > 0:
                units = units[:replay_units]
            for unit in units:
                _, rows, _, _ = cluster(case, int(unit), stage=1)
                current = pd.DataFrame(rows).set_index('method').sort_index()
                saved = archived.loc[archived.unit == unit].set_index('method').sort_index()
                for column in saved.select_dtypes(include='number').columns:
                    np.testing.assert_allclose(current[column], saved[column],
                        rtol=2e-9, atol=2e-9, equal_nan=True, err_msg=f'{case}/{unit}/{column}')
                current.to_csv(output_dir / f'case_{case:02d}_unit_{unit:03d}.csv')
                report['synthetic_clusters_replayed'].append({'case': case, 'unit': int(unit)})
    (output_dir / 'verification.json').write_text(json.dumps(report, indent=2) + '\n', encoding='utf-8')
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir', type=Path, default=Path('r2_reproduced'))
    parser.add_argument('--replay-cases', type=int, nargs='*', default=[])
    parser.add_argument('--replay-units', type=int, default=1,
                        help='First N archived units per selected case; 0 means all')
    args = parser.parse_args()
    if args.replay_units < 0:
        parser.error('--replay-units must be nonnegative')
    run(args.output_dir, args.replay_cases, args.replay_units)
