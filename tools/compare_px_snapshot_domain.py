#!/usr/bin/env python3
"""Measure source sensitivity to EM boundaries with unchanged interior meshes."""
import argparse
import json
from pathlib import Path
import numpy as np
from compare_px_snapshot_em import difference
from compare_px_em_study import load_mode, compare_samples


def component_changes(before, after):
    weights = after[:, 4]
    result = {}
    for name, column in (('axial_force', 12), ('radial_force', 13)):
        denominator = np.sum(weights*after[:, column]**2)
        numerator = np.sum(weights*(before[:, column]-after[:, column])**2)
        if denominator == 0 and numerator != 0:
            raise AssertionError(f'Nonzero {name} change against a zero reference component')
        result[name] = float(np.sqrt(numerator/denominator)) if denominator else 0.
    return result


def source_difference(before, after, settings):
    result = difference(before, after, settings)
    for mode in ('current', 'power'):
        result[mode].update(component_changes(load_mode(before,mode),load_mode(after,mode)))
    return result


def stability(paths, settings):
    base_coarse, base_fine, expanded_coarse, expanded_fine = paths
    result = {}
    for mode in ('current', 'power'):
        a0, a1, b0, b1 = [load_mode(p, mode) for p in paths]
        for values in (a0, a1, b0):
            compare_samples(values, b1, settings['physical_sample_match_m'])
        corrected = b0.copy()
        corrected[:, 5:] = b0[:, 5:] - a0[:, 5:] + a1[:, 5:]
        fields = compare_samples(corrected, b1, settings['physical_sample_match_m'])
        fields.update(component_changes(corrected,b1))
        scalar = 'power_W' if mode == 'current' else 'coil_current_A'
        values = [json.loads((p/'summary.json').read_text())['modes'][mode][scalar] for p in paths]
        fields['power' if mode == 'current' else 'current'] = abs((values[2]-values[0])-(values[3]-values[1]))/abs(values[3])
        result[mode] = fields
    return result


def maximum(metrics):
    return max(value for fields in metrics.values() for value in fields.values())


def evaluate(directory, study):
    settings = study['em']
    domain = settings['domain_study']
    limit = settings['relative_change']
    comparisons = {}
    for case in domain['comparisons']:
        base0, base1 = [directory/name/'solution' for name in case['base']]
        expanded0, expanded1 = [directory/name/'solution' for name in case['expanded']]
        coarse = source_difference(base0, expanded0, settings)
        fine = source_difference(base1, expanded1, settings)
        delta = stability([base0, base1, expanded0, expanded1], settings)
        fine_max = maximum(fine)
        stability_max = maximum(delta)
        comparisons[case['name']] = dict(coarse=coarse, fine=fine, resolution_stability=delta,
                                         maximum_fine_relative_change=fine_max,
                                         maximum_stability_relative_change=stability_max,
                                         source_goal_status='PASS' if max(fine['power']['heating'], fine['power']['axial_force'], fine['power']['radial_force']) <= limit else 'FAIL',
                                         status='PASS' if fine_max <= limit and stability_max <= limit else 'FAIL')
    before, after = domain['exterior_refinement']
    exterior = source_difference(directory/before/'solution', directory/after/'solution', settings)
    exterior_max = maximum(exterior)
    control = domain['mpi_control']
    partition = source_difference(directory/control/'solution', directory/control/'solution-mpi2', settings)
    partition_max = maximum(partition)
    material_errors = {}
    for case in domain['cases']:
        summary = json.loads((directory/case['id']/'solution/summary.json').read_text())
        material_errors[case['id']] = max(mode['material_projection_L2_error'] for mode in summary['modes'].values())
    # Only refined interiors are candidates for the final source-accuracy check.
    final_material = max(material_errors[c['id']] for c in domain['cases'] if c['uniform_refinements'] == 1)
    passed = all(row['status'] == 'PASS' for row in comparisons.values())
    passed &= exterior_max <= limit and partition_max <= settings['relative_partition_agreement']
    passed &= final_material <= study['acceptance']['conductivity_relative_L2_error']
    return dict(status='PASS' if passed else 'FAIL', relative_change_limit=limit, comparisons=comparisons,
                exterior_refinement=dict(metrics=exterior,maximum_relative_change=exterior_max,
                                         status='PASS' if exterior_max <= limit else 'FAIL'),
                partition=dict(metrics=partition,maximum_relative_difference=partition_max,
                               status='PASS' if partition_max <= settings['relative_partition_agreement'] else 'FAIL'),
                material_projection_errors=material_errors,
                final_material_status='PASS' if final_material <= study['acceptance']['conductivity_relative_L2_error'] else 'FAIL',
                interpretation='Boundary comparisons for this frozen LTE state; source_goal_status uses fixed-power heat/force. Overall status also requires supporting fields/scalars, resolution stability, exterior grading and MPI/material checks. Not a universal PX operating-state validation.')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--directory', type=Path, required=True)
    parser.add_argument('--study', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    result = evaluate(args.directory, json.loads(args.study.read_text()))
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    print(json.dumps(result, indent=2))
    if result['status'] != 'PASS':
        raise AssertionError('PX EM boundary/source sensitivity requirements failed; see recorded metrics')


if __name__ == '__main__':
    main()
