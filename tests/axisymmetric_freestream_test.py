#!/usr/bin/env python3
"""Sustained Euler/CNS freestream preservation against the physical exact state."""
import argparse
import csv
import json
import math
from pathlib import Path
import xml.etree.ElementTree as ET

import numpy as np
import pyvista as pv

EXACT_STATE = np.array([1.0, 2.0, 0.0, (1.0 / 1.4) / 0.4 + 2.0])
COMPONENT_SCALE = np.array([1.0, 2.0, 2.0, EXACT_STATE[3]])
FINAL_TIME = 5.0
DT = 0.001
LINF_TOLERANCE = 1.0e-10
L2_TOLERANCE = 1.0e-11


def write_mesh(path, distorted):
    """128 bilinear quads, straight external faces and an exact r=0 axis."""
    nz, nr = 16, 8
    node = lambda i, j: 1 + i + (nz + 1) * j
    lines = ['$MeshFormat', '2.2 0 8', '$EndMeshFormat', '$PhysicalNames', '5',
             '1 1 "bottom"', '1 2 "right"', '1 3 "lid"', '1 4 "left"',
             '2 5 "fluid"', '$EndPhysicalNames', '$Nodes', str((nz + 1) * (nr + 1))]
    for j in range(nr + 1):
        for i in range(nz + 1):
            z, r = i / nz, 0.5 * j / nr
            if distorted:
                interior_shape = math.sin(math.pi * i / nz) * math.sin(math.pi * j / nr)
                z += 0.018 * interior_shape * math.sin(3 * math.pi * j / nr)
                r += 0.014 * interior_shape * math.sin(4 * math.pi * i / nz)
            lines.append(f'{node(i,j)} {z:.17g} {r:.17g} 0')
    lines += ['$EndNodes', '$Elements', str(nz * nr + 2 * nz + 2 * nr)]
    edges = [(1, [(node(i,0), node(i+1,0)) for i in range(nz)]),
             (2, [(node(nz,j), node(nz,j+1)) for j in range(nr)]),
             (3, [(node(i+1,nr), node(i,nr)) for i in range(nz)]),
             (4, [(node(0,j+1), node(0,j)) for j in range(nr)])]
    element = 1
    for tag, pairs in edges:
        for left, right in pairs:
            lines.append(f'{element} 1 2 {tag} {tag} {left} {right}')
            element += 1
    for j in range(nr):
        for i in range(nz):
            lines.append(f'{element} 3 2 5 5 {node(i,j)} {node(i+1,j)} {node(i+1,j+1)} {node(i,j+1)}')
            element += 1
    path.write_text('\n'.join(lines + ['$EndElements']) + '\n')


def prepare(source, results, axisymmetric=True):
    results.mkdir(parents=True, exist_ok=True)
    for model, directory in [('euler', 'Euler'), ('cns', 'NavierStokes')]:
        base = json.loads((source / f'TestCases/Axisymmetric/{directory}/UniformFlow/config.json').read_text())
        for geometry in ['straight', 'distorted']:
            case = results / f'{model}-{geometry}'
            case.mkdir(parents=True, exist_ok=True)
            mesh = case / 'mesh.msh'
            write_mesh(mesh, geometry == 'distorted')
            config = json.loads(json.dumps(base))
            config['compileTime']['AXISYMMETRIC'] = axisymmetric
            runtime = config['runTime']
            if not axisymmetric:
                runtime['conditions']['boundary_conditions']['bottom'] = {'type': 'slip'}
            runtime.update(order=2, mesh_file=str(mesh.resolve()), flow_model=model,
                           gas_model='cpg', R_gas=1.0, gamma=1.4, mu=0.006, Pr=0.72,
                           variable_dt=False, dt=DT, final_time=FINAL_TIME,
                           nsteps_max=5002, print_interval=500, nancheck_steps=1,
                           visualize=True, paraview=True, visit=False, vis_steps=500,
                           initial_save_dt=0.5, refined_save_dt=0.5,
                           output_file_path=str(case.resolve()), alpha_max=0.0,
                           visualization={'mesh_mode': 'gll_subcells',
                                          'fields': ['density', 'velocity', 'pressure', 'specific_total_energy']})
            (case / 'config.json').write_text(json.dumps(config, indent=2) + '\n')


def field_errors(mesh, axisymmetric=True):
    density = np.asarray(mesh['Density'])
    velocity = np.asarray(mesh['Velocity'])
    energy = np.asarray(mesh['Specific Total Energy'])
    state = np.column_stack((density, density * velocity[:, 0],
                             density * velocity[:, 1], density * energy))
    if not np.isfinite(state).all() or not np.isfinite(mesh['Pressure']).all():
        raise ValueError('nonfinite saved state')
    if np.min(density) <= 0 or np.min(mesh['Pressure']) <= 0:
        raise ValueError('nonpositive density or pressure')
    error = (state - EXACT_STATE) / COMPONENT_SCALE
    linf = np.max(np.abs(error), axis=0)
    # Physical integral of squared bilinear visualization error on GLL subcells.
    # No point merging: distinct DG traces are retained.
    if set(mesh.cells_dict) != {9}:
        raise ValueError('expected linear quad GLL subcells')
    cells = mesh.cells_dict[9]
    coordinates = np.asarray(mesh.points)[cells, :2]
    values = error[cells]
    integral = np.zeros(4)
    volume = 0.0
    nodes, weights = np.polynomial.legendre.leggauss(3)
    for xi, wx in zip(nodes, weights):
        for eta, wy in zip(nodes, weights):
            shape = np.array([(1-xi)*(1-eta), (1+xi)*(1-eta),
                              (1+xi)*(1+eta), (1-xi)*(1+eta)]) / 4
            dxi = np.array([-(1-eta), 1-eta, 1+eta, -(1+eta)]) / 4
            deta = np.array([-(1-xi), -(1+xi), 1+xi, 1-xi]) / 4
            tangent_xi = np.einsum('cij,i->cj', coordinates, dxi)
            tangent_eta = np.einsum('cij,i->cj', coordinates, deta)
            jacobian = tangent_xi[:, 0] * tangent_eta[:, 1] - tangent_xi[:, 1] * tangent_eta[:, 0]
            if np.any(jacobian <= 0):
                raise ValueError('nonpositive subcell Jacobian')
            radius = np.einsum('ci,i->c', coordinates[:, :, 1], shape)
            physical_weight = 2 * np.pi * radius if axisymmetric else np.ones_like(radius)
            measure = wx * wy * physical_weight * jacobian
            interpolated = np.einsum('cij,i->cj', values, shape)
            integral += np.sum(measure[:, None] * interpolated**2, axis=0)
            volume += float(np.sum(measure))
    metrics = {'linf': linf.tolist(),
               'weighted_l2_rms': np.sqrt(integral / volume).tolist(),
               'physical_volume': volume,
               'max_transverse_velocity_over_Uinf': float(np.max(np.abs(velocity[:, 1])) / 2),
               'pressure_linf_relative': float(np.max(np.abs(np.asarray(mesh['Pressure']) - 1/1.4)) / (1/1.4))}
    if axisymmetric:
        axis = np.abs(mesh.points[:, 1]) <= 1.0e-12
        if not np.any(axis):
            raise ValueError('mesh does not exercise axis')
        metrics['axis_max_abs_ur_over_Uinf'] = float(np.max(np.abs(velocity[axis, 1])) / 2)
        metrics['cylindrical_volume'] = volume
        metrics['cylindrical_l2_rms'] = metrics['weighted_l2_rms']
    else:
        metrics['cartesian_l2_rms'] = metrics['weighted_l2_rms']
    return metrics



def growth_diagnostics(history, error_key='linf'):
    """Describe observed growth without assigning a new numerical acceptance gate."""
    times = np.array([row['time'] for row in history])
    errors = np.array([row[error_key] for row in history])
    duration = times[-1]-times[0]
    early = (times > times[0]) & (times <= times[0]+.25*duration)
    late = times >= times[0]+.75*duration
    if not np.any(early):
        early[0] = True
    early_max = np.max(errors[early], axis=0)
    late_max = np.max(errors[late], axis=0)
    slope = np.zeros(errors.shape[1])
    if np.count_nonzero(late) > 1 and np.ptp(times[late]) > 0:
        centered_time = times[late]-np.mean(times[late])
        slope = np.sum(centered_time[:,None]*errors[late],axis=0)/np.sum(centered_time**2)
    return {'early_window_max':early_max.tolist(), 'late_window_max':late_max.tolist(),
            'late_minus_early_max':(late_max-early_max).tolist(),
            'late_window_slope_per_time':slope.tolist(),
            'final_error':errors[-1].tolist(),
            'maximum_error':np.max(errors,axis=0).tolist(),
            'maximum_in_reference_epsilons':(np.max(errors,axis=0)/np.finfo(float).eps).tolist(),
            'acceptance':'diagnostic only; existing amplitude limits remain unchanged'}


def check_case(case, axisymmetric=True):
    series = list(case.rglob('ParaView.pvd'))
    if len(series) != 1:
        raise ValueError(f'expected one ParaView series, found {len(series)}')
    datasets = ET.parse(series[0]).getroot().findall('.//DataSet')
    times = [float(d.attrib['timestep']) for d in datasets]
    if len(times) < 11 or abs(times[0]) > 1e-12 or abs(times[-1] - FINAL_TIME) > 1e-10:
        raise ValueError(f'incomplete time coverage: {times}')
    if np.max(np.diff(times)) > 0.501:
        raise ValueError('missing intermediate saved states')
    history = []
    for time, data in zip(times, datasets):
        metrics = field_errors(pv.read(series[0].parent / data.attrib['file']), axisymmetric)
        history.append({'time': time, **metrics})
    passed = all(max(row['linf']) <= LINF_TOLERANCE and
                 max(row['weighted_l2_rms']) <= L2_TOLERANCE and
                 row['max_transverse_velocity_over_Uinf'] <= LINF_TOLERANCE and
                 row['pressure_linf_relative'] <= LINF_TOLERANCE and
                 abs(row['physical_volume'] - (np.pi/4 if axisymmetric else 0.5)) < 1e-11 for row in history)
    return {'passed': passed, 'saved_states': len(history), 'final_time': times[-1],
            'flow_through_times': times[-1] * 2, 'history': history,
            'growth': growth_diagnostics(history)}


def check(results, axisymmetric=True):
    records = {}
    for model in ['euler', 'cns']:
        for geometry in ['straight', 'distorted']:
            name = f'{model}-{geometry}'
            try:
                log = (results / name / 'run.log').read_text()
                if ('Simulation is Axisymmetric' in log) != axisymmetric:
                    raise ValueError('runtime geometry does not match requested test')
                expected_model = 'Euler' if model == 'euler' else 'NavierStokes'
                if f'FlowModel: {expected_model}' not in log:
                    raise ValueError('runtime flow model does not match requested test')
                records[name] = check_case(results / name, axisymmetric)
            except Exception as error:
                records[name] = {'passed': False, 'error': str(error)}
    summary = {'geometry': 'axisymmetric' if axisymmetric else 'cartesian-2d',
               'measure': '2*pi*r*dA' if axisymmetric else 'dA',
               'passed': all(row['passed'] for row in records.values()),
               'exact_conservative_state': EXACT_STATE.tolist(),
               'component_scales': COMPONENT_SCALE.tolist(),
               'linf_tolerance': LINF_TOLERANCE, 'l2_rms_tolerance': L2_TOLERANCE,
               'cases': records}
    (results / 'assessment.json').write_text(json.dumps(summary, indent=2, allow_nan=False) + '\n')
    with (results / 'errors.csv').open('w') as output:
        columns = ['case', 'time', 'component', 'normalized_linf', 'weighted_l2_rms', 'max_transverse_velocity_over_Uinf', 'axis_max_abs_ur_over_Uinf']
        writer = csv.DictWriter(output, fieldnames=columns)
        writer.writeheader()
        for name, record in records.items():
            for row in record.get('history', []):
                components = ['rho', 'rho_uz', 'rho_ur', 'rho_E'] if axisymmetric else ['rho', 'rho_ux', 'rho_uy', 'rho_E']
                for component, linf, l2 in zip(components, row['linf'], row['weighted_l2_rms']):
                    writer.writerow(dict(case=name, time=row['time'], component=component,
                                         normalized_linf=linf, weighted_l2_rms=l2,
                                         max_transverse_velocity_over_Uinf=row['max_transverse_velocity_over_Uinf'],
                                         axis_max_abs_ur_over_Uinf=row.get('axis_max_abs_ur_over_Uinf', '')))
    print(json.dumps({name: {k:v for k,v in record.items() if k != 'history'} for name,record in records.items()}, indent=2))
    if not summary['passed']:
        raise SystemExit('freestream preservation FAILED; see assessment.json')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action', choices=['prepare', 'check'])
    parser.add_argument('--source', type=Path, required=True)
    parser.add_argument('--results', type=Path, required=True)
    parser.add_argument('--geometry', choices=['axisymmetric', 'cartesian'], default='axisymmetric')
    args = parser.parse_args()
    if args.action == 'prepare':
        prepare(args.source.resolve(), args.results.resolve(), args.geometry == 'axisymmetric')
    else:
        check(args.results.resolve(), args.geometry == 'axisymmetric')
