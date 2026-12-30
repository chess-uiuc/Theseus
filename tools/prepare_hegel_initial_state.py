#!/usr/bin/env python3
"""Interpolate structured CGNS physical fields onto exported Theseus DG nodes."""
import argparse
import json
from pathlib import Path
import numpy as np
import pyvista as pv
import vtk


FIELDS = ['rho', 'p', 'T', 'u', 'v', 'w']


def smoothstep(value):
    value = np.clip(value, 0., 1.)
    return value*value*(3.-2.*value)


class Zone:
    def __init__(self, name, grid):
        self.name, self.grid = name, grid
        self.nx, self.ny, nz = grid.dimensions
        if nz != 1 or min(self.nx, self.ny) < 2:
            raise ValueError('Expected a two-dimensional structured CGNS zone')
        if all(f in grid.cell_data for f in FIELDS):
            self.centered = True
            data, shape = grid.cell_data, (self.ny-1, self.nx-1, 6)
        elif all(f in grid.point_data for f in FIELDS):
            self.centered = False
            data, shape = grid.point_data, (self.ny, self.nx, 6)
        else:
            raise ValueError('Required physical fields must share Vertex or CellCenter location')
        self.values = np.column_stack([data[f] for f in FIELDS]).reshape(shape)
        if not np.isfinite(self.values).all() or np.any(self.values[:, :, :3] <= 0):
            raise ValueError('Source density/pressure/temperature must be finite and positive')
        self.locator = vtk.vtkStaticCellLocator()
        self.locator.SetDataSet(grid)
        self.locator.BuildLocator()
        self.bounds = grid.bounds
        self.center_grid = None
        if self.centered and min(self.nx, self.ny) > 2:
            # Interpolate through physical cell-center coordinates, not equally
            # spaced logical indices: the supplied meshes are strongly graded.
            self.center_points = grid.cell_centers().points.copy()
            self.center_grid = pv.StructuredGrid()
            self.center_grid.points = self.center_points
            self.center_grid.dimensions = (self.nx-1, self.ny-1, 1)
            self.center_locator = vtk.vtkStaticCellLocator()
            self.center_locator.SetDataSet(self.center_grid)
            self.center_locator.BuildLocator()

    def sample(self, point, tolerance):
        x = [float(point[0]), float(point[1]), 0.]
        if any(x[i] < self.bounds[2*i]-tolerance or x[i] > self.bounds[2*i+1]+tolerance for i in [0, 1]):
            return None
        cell_id = self.locator.FindCell(x)
        snap = 0.
        if cell_id < 0:
            closest, cid, sid, distance2 = [0.]*3, vtk.reference(0), vtk.reference(0), vtk.reference(0.)
            self.locator.FindClosestPoint(x, closest, cid, sid, distance2)
            snap = np.sqrt(float(distance2))
            if snap > tolerance:
                return None
            cell_id, x = int(cid), closest
        cell = self.grid.GetCell(cell_id)
        closest, pcoords = [0.]*3, [0.]*3
        sid, distance2 = vtk.reference(0), vtk.reference(0.)
        cell.EvaluatePosition(x, closest, sid, pcoords, distance2, [0.]*cell.GetNumberOfPoints())
        i, j = cell_id % (self.nx-1), cell_id // (self.nx-1)
        a, b = i+pcoords[0], j+pcoords[1]
        if self.center_grid is not None:
            center_id = self.center_locator.FindCell(x)
            query = x
            if center_id < 0:
                # Inside the physical zone, but outside its center lattice:
                # extend the nearest center-boundary trace normally.
                query, cid, sid, d2 = [0.]*3, vtk.reference(0), vtk.reference(0), vtk.reference(0.)
                self.center_locator.FindClosestPoint(x, query, cid, sid, d2)
                center_id = int(cid)
            center_cell = self.center_grid.GetCell(center_id)
            cp, unused = [0.]*3, [0.]*3
            center_cell.EvaluatePosition(query, unused, vtk.reference(0), cp,
                                         vtk.reference(0.), [0.]*center_cell.GetNumberOfPoints())
            a = center_id % (self.nx-2)+cp[0]
            b = center_id // (self.nx-2)+cp[1]
        elif self.centered:
            a, b = a-.5, b-.5
        a = np.clip(a, 0., self.values.shape[1]-1)
        b = np.clip(b, 0., self.values.shape[0]-1)
        i0, j0 = int(np.floor(a)), int(np.floor(b))
        i1, j1 = min(i0+1, self.values.shape[1]-1), min(j0+1, self.values.shape[0]-1)
        u, v = a-i0, b-j0
        value = ((1-u)*(1-v)*self.values[j0, i0] + u*(1-v)*self.values[j0, i1]
                 + (1-u)*v*self.values[j1, i0] + u*v*self.values[j1, i1])
        # Odd parity of radial velocity at the symmetry axis; all other fields
        # retain the normal nearest-center trace in a boundary half-cell strip.
        if self.centered and j == 0:
            ids = [cell.GetPointId(k) for k in [0, 1]]
            if max(abs(self.grid.GetPoint(k)[1]) for k in ids) <= tolerance:
                value[4] *= min(1., 2.*pcoords[1])
        return value, snap


def read_zones(path):
    tree = pv.read(path)
    zones = []
    def visit(block, name):
        if isinstance(block, pv.MultiBlock):
            for key in block.keys():
                visit(block[key], name+'/'+str(key))
        elif isinstance(block, pv.StructuredGrid):
            zones.append(Zone(name, block))
    visit(tree, '')
    if not zones:
        raise ValueError('No structured physical zones found')
    return zones


def wall_distances(points, target, names):
    ids = set()
    for name in names:
        if name not in target['boundary_names']:
            raise ValueError('Unknown target wall name: '+name)
        ids.update(target['boundary_names'][name])
    segments = [row['points'] for row in target['boundaries'] if row['attribute'] in ids]
    if not segments:
        return np.full(len(points), np.inf)
    vertices = np.asarray(segments).reshape(-1, 2)
    wall = pv.PolyData(np.column_stack([vertices, np.zeros(len(vertices))]))
    wall.lines = np.column_stack([np.full(len(segments), 2),
                                 np.arange(0, len(vertices), 2), np.arange(1, len(vertices), 2)]).ravel()
    locator = vtk.vtkStaticCellLocator()
    locator.SetDataSet(wall)
    locator.BuildLocator()
    result = []
    for point in points:
        closest, cid, sid, d2 = [0.]*3, vtk.reference(0), vtk.reference(0), vtk.reference(0.)
        locator.FindClosestPoint([point[0], point[1], 0.], closest, cid, sid, d2)
        result.append(np.sqrt(float(d2)))
    return np.asarray(result)


def prepare(zones, target, settings):
    tolerance = settings['coordinate_tolerance_m']
    points = np.asarray(target['points'], dtype=float)
    if tolerance <= 0 or not np.isfinite(points).all():
        raise ValueError('Finite points and positive coordinate tolerance required')
    # Use the same half-away-from-zero coordinate bins as the C++ startup reader.
    bins = (np.sign(points)*np.floor(np.abs(points)/tolerance+.5)).astype(np.int64)
    _, first, inverse = np.unique(bins, axis=0, return_index=True, return_inverse=True)
    points = points[first]
    weights = np.bincount(inverse, weights=np.asarray(target['weights_m3']), minlength=len(first))
    background = settings['background']
    ambient = np.array([background['density'], background['pressure'], background['temperature'], 0., 0., 0.])
    if np.any(ambient[:3] <= 0) or not np.isfinite(ambient).all():
        raise ValueError('Invalid resting background')
    raw, zone_ids, snaps = [], [], []
    for z, radius in points:
        hit = None
        for number, zone in enumerate(zones):
            hit = zone.sample([z-settings['axial_shift_m'], radius], tolerance)
            if hit is not None:
                break
        if hit is None:
            if z < settings['chamber_start_m']-tolerance:
                raise ValueError(f'Uncovered torch point ({z}, {radius}); refusing background fill')
            raw.append(ambient.copy()); zone_ids.append(-1); snaps.append(0.)
        else:
            raw.append(hit[0]); zone_ids.append(number); snaps.append(hit[1])
    raw = np.asarray(raw)
    mapped = raw.copy()
    width = settings['downstream_transition_m']
    if width <= 0:
        raise ValueError('Positive downstream transition width required')
    covered_end = max(zone.bounds[1] for zone in zones)+settings['axial_shift_m']
    blend = smoothstep((covered_end-points[:, 0])/width)
    blend[np.asarray(zone_ids) < 0] = 0.
    mapped = blend[:, None]*mapped+(1-blend[:, None])*ambient
    speed = np.linalg.norm(mapped[:, 3:5], axis=1)
    velocity_factor = np.ones(len(points))
    if settings['adapt_velocity']:
        low, high = settings['weak_speed_m_s']
        if not 0 <= low < high:
            raise ValueError('Weak-flow transition requires 0 <= low < high')
        chamber = smoothstep((points[:, 0]-settings['chamber_start_m'])/settings['chamber_transition_m'])
        velocity_factor *= 1-chamber*(1-smoothstep((speed-low)/(high-low)))
        distance = wall_distances(points, target, settings['wall_names'])
        width = np.where(points[:, 0] < settings['chamber_start_m'],
                         settings['torch_wall_width_m'], settings['chamber_wall_width_m'])
        if np.any(width <= 0):
            raise ValueError('Positive wall adaptation widths required')
        velocity_factor *= smoothstep(distance/width)
        mapped[:, 3:5] *= velocity_factor[:, None]
    mapped[np.abs(points[:, 1]) <= tolerance, 4] = 0.
    thermo = settings['thermodynamics']
    if thermo not in ['pressure_temperature', 'density_temperature']:
        raise ValueError('Unsupported thermodynamic input pair')
    column = 1 if thermo == 'pressure_temperature' else 0
    samples = np.column_stack([points, mapped[:, column], mapped[:, 2], mapped[:, 3:5]])
    if not np.isfinite(samples).all() or np.any(samples[:, 2:4] <= 0):
        raise ValueError('Invalid interpolated state')
    report = dict(source_zones=[z.name for z in zones], source_zone_counts=np.bincount(np.asarray(zone_ids)+1).tolist(),
                  points=len(points), sampled_volume_m3=float(weights.sum()),
                  background_volume_m3=float(weights[np.asarray(zone_ids)<0].sum()),
                  transition_volume_m3=float(weights[(blend>0)&(blend<1)].sum()),
                  velocity_treatment_volume_m3=float(weights[velocity_factor<1].sum()),
                  velocity_changed_volume_m3=float(weights[(velocity_factor<1)&(speed>0)].sum()),
                  maximum_coordinate_snap_m=float(max(snaps)),
                  omitted_swirl_max_m_s=float(np.max(np.abs(raw[:, 5]))),
                  maximum_velocity_change_m_s=float(np.max(np.linalg.norm(mapped[:, 3:5]-raw[:, 3:5], axis=1))),
                  pressure_range_Pa=[float(mapped[:, 1].min()), float(mapped[:, 1].max())],
                  temperature_range_K=[float(mapped[:, 2].min()), float(mapped[:, 2].max())],
                  settings=settings)
    audit = dict(points=points.tolist(), weights_m3=weights.tolist(), source=raw.tolist(),
                 mapped=mapped.tolist(), zone_ids=zone_ids, source_blend=blend.tolist(),
                 velocity_factor=velocity_factor.tolist())
    return dict(thermodynamics=thermo, samples=samples.tolist()), report, audit


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--snapshot', type=Path, required=True)
    parser.add_argument('--target', type=Path, required=True)
    parser.add_argument('--settings', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    data, report, audit = prepare(read_zones(args.snapshot), json.loads(args.target.read_text()),
                                  json.loads(args.settings.read_text()))
    for name, value in [('initial-state.json', data), ('mapping-report.json', report), ('mapping-audit.json', audit)]:
        (args.output/name).write_text(json.dumps(value, separators=(',', ':'))+'\n')
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    main()
