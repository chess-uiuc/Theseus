#!/usr/bin/env python3
"""Check a fixed-power source candidate against a farther EM reference domain."""
import argparse
import json
import math
from pathlib import Path

from check_px_linear_residuals import check as residual_passes
from compare_px_snapshot_domain import source_difference

SOURCE_FIELDS = ('heating', 'axial_force', 'radial_force')


def source_goal(metrics, limit):
    changes = {name: metrics['power'][name] for name in SOURCE_FIELDS}
    passed = all(math.isfinite(value) and 0 <= value <= limit
                 for value in changes.values())
    return dict(status='PASS' if passed else 'FAIL', relative_changes=changes)


def evaluate(directory, study, operating):
    settings = study['em']
    selection = settings['domain_study']['far_reference']
    target = operating['absorbed_power']
    if not math.isfinite(target) or target <= 0:
        raise ValueError('Far-reference study requires positive fixed absorbed power')
    cases = {}
    for role, name in selection.items():
        path = directory/name/'solution'
        summary = json.loads((path/'summary.json').read_text())
        residuals = {}
        for mode in ('current', 'power'):
            report = json.loads((path/f'{mode}-linear-solve.json').read_text())
            residuals[mode] = dict(report=report,
                                  status='PASS' if residual_passes(report) else 'FAIL')
        power = summary['modes']['power']['power_W']
        power_error = abs(power/target-1)
        position_error = max(row['position_error_m'] for row in summary['modes'].values())
        scaling_error = max(row['amplitude_scaling_error'] for row in summary['modes'].values())
        reference_current = summary['modes']['current']['coil_current_A']
        expected_current = settings['fixed_current_A']
        current_error = abs(reference_current-expected_current)/max(1., abs(expected_current))
        numeric = (power_error, position_error, scaling_error, current_error)
        valid = all(math.isfinite(value) and value >= 0 for value in numeric)
        valid &= all(row['status'] == 'PASS' for row in residuals.values())
        valid &= power_error <= settings['relative_power_budget']
        valid &= position_error <= settings['physical_sample_match_m']
        valid &= scaling_error < settings['relative_amplitude_scaling']
        valid &= current_error < settings['relative_amplitude_scaling']
        cases[role] = dict(case=name, status='PASS' if valid else 'FAIL',
                           residuals=residuals, power_W=power,
                           relative_power_error=power_error,
                           position_error_m=position_error, scaling_error=scaling_error)

    candidate = directory/selection['candidate']/'solution'
    near = directory/selection['near_reference']/'solution'
    far = directory/selection['far_reference']/'solution'
    comparisons = {
        'candidate_to_near': source_difference(candidate, near, settings),
        'candidate_to_far': source_difference(candidate, far, settings),
        'near_to_far': source_difference(near, far, settings),
    }
    limit = settings['relative_change']
    goals = {name: source_goal(metrics, limit) for name, metrics in comparisons.items()}
    passed = all(case['status'] == 'PASS' for case in cases.values())
    passed &= goals['candidate_to_far']['status'] == 'PASS'
    passed &= goals['near_to_far']['status'] == 'PASS'
    return dict(status='PASS' if passed else 'FAIL', target_power_W=target,
                relative_source_change_limit=limit, cases=cases,
                comparisons=comparisons, source_goals=goals,
                interpretation='Acceptance uses fixed-power heating and each force component for candidate-to-far and near-to-far. Fixed-current and E/B/current diagnostics are retained. This is finite-domain sensitivity for the frozen LTE state/source window, not an infinite-domain or pointwise-error bound.')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--directory', type=Path, required=True)
    parser.add_argument('--study', type=Path, required=True)
    parser.add_argument('--operating', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    try:
        result = evaluate(args.directory, json.loads(args.study.read_text()),
                          json.loads(args.operating.read_text())['runTime']['em_coupling'])
    except (OSError, KeyError, ValueError, AssertionError) as error:
        result = dict(status='FAIL', error=str(error))
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    print(json.dumps(result, indent=2))
    if result['status'] != 'PASS':
        raise SystemExit('Far-reference source criteria failed; see measured results')


if __name__ == '__main__':
    main()
