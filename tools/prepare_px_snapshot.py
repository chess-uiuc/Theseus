#!/usr/bin/env python3
"""Prepare the supplied tensor-product LTE torch field for conductivity evaluation."""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np


def bilinear(axis_z, axis_r, values, z, r):
    axis_z = np.asarray(axis_z)
    axis_r = np.asarray(axis_r)
    values = np.asarray(values)
    z, r = np.broadcast_arrays(np.asarray(z), np.asarray(r))
    if len(axis_z) < 2 or len(axis_r) < 2 or not np.all(np.diff(axis_z) > 0) or not np.all(np.diff(axis_r) > 0):
        raise ValueError('Material axes must be finite, strictly increasing and have at least two points')
    if not np.isfinite(axis_z).all() or not np.isfinite(axis_r).all() or not np.isfinite(values).all():
        raise ValueError('Material grid must be finite')
    if values.shape != (len(axis_r), len(axis_z)):
        raise ValueError('Material array shape differs from its axes')
    if not np.isfinite(z).all() or not np.isfinite(r).all():
        raise ValueError('Material sample coordinates must be finite')
    if (z < axis_z[0]).any() or (z > axis_z[-1]).any() or (r < axis_r[0]).any() or (r > axis_r[-1]).any():
        raise ValueError('Material extrapolation is forbidden')
    i = np.clip(np.searchsorted(axis_z, z, side='right') - 1, 0, len(axis_z) - 2)
    j = np.clip(np.searchsorted(axis_r, r, side='right') - 1, 0, len(axis_r) - 2)
    u = (z - axis_z[i]) / (axis_z[i + 1] - axis_z[i])
    v = (r - axis_r[j]) / (axis_r[j + 1] - axis_r[j])
    return ((1-u)*(1-v)*values[j, i] + u*(1-v)*values[j, i+1]
            + (1-u)*v*values[j+1, i] + u*v*values[j+1, i+1])


def refined_axis(axis, factor):
    if not isinstance(factor, int) or factor < 1:
        raise ValueError('Material refinement must be a positive integer')
    return np.concatenate([np.linspace(a, b, factor+1)[:-1] for a, b in zip(axis, axis[1:])] + [np.asarray(axis[-1:])])


def prepare(grid, study):
    nx, ny, nz = grid.dimensions
    if nz != 1 or nx < 2 or ny < 2:
        raise ValueError('Snapshot zone must be a two-dimensional structured field')
    points = np.asarray(grid.points).reshape(ny, nx, 3)
    z = points[0, :, 0] + study['axial_shift_m']
    r = points[:, 0, 1].copy()
    tolerance = study['coordinate_tolerance_m']
    error = max(float(np.max(np.abs(points[:, :, 0] + study['axial_shift_m'] - z))),
                float(np.max(np.abs(points[:, :, 1] - r[:, None]))),
                float(np.max(np.abs(points[:, :, 2]))))
    if error > tolerance:
        raise ValueError('Snapshot zone is not tensor-product within the coordinate tolerance')
    # These are measured coordinate roundoff, not changes to physical geometry.
    r[0] = 0. if abs(r[0]) <= tolerance else r[0]
    names = [('rho', 'rho'), ('temperature', 'T'), ('reference_pressure', 'p')]
    physical_z, physical_r = z.copy(), r.copy()
    if all(source in grid.point_data for _, source in names):
        location = 'Vertex'
        source_shape = (ny, nx)
        source_fields = grid.point_data
        native_z, native_r = np.meshgrid(z, r)
        reconstruction = 'bilinear vertex samples'
    elif all(source in grid.cell_data for _, source in names):
        location = 'CellCenter'
        source_shape = (ny - 1, nx - 1)
        source_fields = grid.cell_data
        centers_z = (z[:-1] + z[1:]) / 2
        centers_r = (r[:-1] + r[1:]) / 2
        native_z, native_r = np.meshgrid(centers_z, centers_r)
        z = np.concatenate(([z[0]], centers_z, [z[-1]]))
        r = np.concatenate(([r[0]], centers_r, [r[-1]]))
        reconstruction = 'bilinear cell-center samples with constant boundary strips'
    else:
        raise ValueError('Snapshot rho,T,p must share Vertex or CellCenter data location')
    native_fields = {out: np.asarray(source_fields[source]).reshape(source_shape)
                     for out, source in names}
    if any(not np.isfinite(a).all() or (a <= 0).any() for a in native_fields.values()):
        raise ValueError('Snapshot density, temperature and pressure must be finite and positive')
    fields = {name: np.pad(a, 1, mode='edge') if location == 'CellCenter' else a
              for name, a in native_fields.items()}
    groups = {'native': dict(z=native_z.ravel().tolist(), r=native_r.ravel().tolist(),
                             **{name: a.ravel().tolist() for name, a in native_fields.items()})}
    for factor in study['material_refinements']:
        az = refined_axis(z, factor)
        ar = refined_axis(r, factor)
        zz, rr = np.meshgrid(az, ar)
        groups[f'nodes-{factor}'] = dict(axis_z=az.tolist(), axis_r=ar.tolist(),
                                      **{name: bilinear(z, r, a, zz, rr).ravel().tolist()
                                         for name, a in fields.items()})
    # Independent two-point Gauss samples in every original physical cell,
    # away from both the source centers and material refinement nodes.
    samples_z, samples_r, weights = [], [], []
    fractions = ((1-1/np.sqrt(3))/2, (1+1/np.sqrt(3))/2)
    for v in fractions:
        for u in fractions:
            zz, rr = np.meshgrid(physical_z[:-1] + u*np.diff(physical_z),
                                 physical_r[:-1] + v*np.diff(physical_r))
            weight = 2*np.pi*rr*np.diff(physical_r)[:, None]*np.diff(physical_z)[None, :]/4
            samples_z.extend(zz.ravel())
            samples_r.extend(rr.ravel())
            weights.extend(weight.ravel())
    groups['validation'] = dict(z=samples_z, r=samples_r, weights=weights,
                              **{name: bilinear(z, r, a, samples_z, samples_r).tolist()
                                 for name, a in fields.items()})
    return dict(format_version=1, mixture=study['mixture'],
                coordinate_tensor_error_m=error, source_field_location=location,
                reconstruction=reconstruction, groups=groups)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--snapshot', type=Path, required=True)
    parser.add_argument('--study', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    import pyvista as pv
    study = json.loads(args.study.read_text())
    grid = pv.read(args.snapshot)[0][study['zone']]['Internal']
    result = prepare(grid, study)
    result['source'] = dict(path=str(args.snapshot.resolve()),
                           sha256=hashlib.sha256(args.snapshot.read_bytes()).hexdigest(),
                           zone=study['zone'])
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, allow_nan=False) + '\n')
    print('Prepared', {name: len(g['rho']) for name, g in result['groups'].items()}, flush=True)


if __name__ == '__main__':
    main()
