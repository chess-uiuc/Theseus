#!/usr/bin/env python3
"""Check EOS agreement and conductivity interpolation against independent samples."""
import argparse
import json
from pathlib import Path
import numpy as np
from prepare_px_snapshot import bilinear


def relative_norm(actual, expected, weights):
    if actual.size == 0 or actual.shape != expected.shape or actual.shape != weights.shape:
        raise ValueError('Physical norm arrays must have matching shapes')
    if not all(np.isfinite(a).all() for a in (actual, expected, weights)) or (weights <= 0).any():
        raise ValueError('Physical norm inputs must be finite, with positive weights')
    denominator = np.sum(weights*expected**2)
    numerator = np.sum(weights*(actual-expected)**2)
    if denominator == 0:
        return 0. if numerator == 0 else float('inf')
    return float(np.sqrt(numerator/denominator))


def evaluate(data, study):
    if data.get('evaluation_status') != 'PASS':
        raise AssertionError('Material evaluation did not finish')
    native = data['groups']['native']
    native_pressure = np.asarray(native['pressure'])
    reference_pressure = np.asarray(native['reference_pressure'])
    if not np.isfinite(native_pressure).all() or not np.isfinite(reference_pressure).all() or (native_pressure <= 0).any() or (reference_pressure <= 0).any():
        raise AssertionError('Native pressure arrays must be finite and positive')
    pressure_error = float(np.max(np.abs(native_pressure/reference_pressure-1)))
    validation = data['groups']['validation']
    expected = np.asarray(validation['conductivity'])
    weights = np.asarray(validation['weights'])
    if (expected < 0).any():
        raise AssertionError('Negative electrical conductivity')
    interpolation = []
    for factor in study['material_refinements']:
        group = data['groups'][f'nodes-{factor}']
        values = np.asarray(group['conductivity']).reshape(len(group['axis_r']), len(group['axis_z']))
        if (values < 0).any():
            raise AssertionError('Negative nodal conductivity')
        sampled = bilinear(group['axis_z'], group['axis_r'], values, validation['z'], validation['r'])
        error = relative_norm(sampled, expected, weights)
        interpolation.append(dict(refinement=factor,relative_L2_error=error,
                                  status='PASS' if error <= study['acceptance']['conductivity_relative_L2_error'] else 'FAIL'))
    pressure_status = 'PASS' if pressure_error <= study['acceptance']['native_pressure_relative_error'] else 'FAIL'
    return dict(status='PASS' if pressure_status == 'PASS' and interpolation[-1]['status'] == 'PASS' else 'FAIL',
                pressure=dict(maximum_native_relative_error=pressure_error,status=pressure_status),
                interpolation=interpolation,
                validation_conductivity_range_S_per_m=[float(expected.min()),float(expected.max())],
                physical_validation_volume_m3=float(weights.sum()),
                note='Final material refinement must meet the interpolation goal; all earlier errors are retained. This is not an EM-domain convergence result.')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--material', type=Path, required=True)
    parser.add_argument('--study', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    result = evaluate(json.loads(args.material.read_text()),json.loads(args.study.read_text()))
    args.output.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(json.dumps(result,indent=2))
    if result['status'] != 'PASS':
        raise AssertionError('PX snapshot material checks failed; see recorded results')


if __name__ == '__main__':
    main()
