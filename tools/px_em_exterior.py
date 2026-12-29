"""Add conforming graded exterior strips without changing legacy EM interior cells."""
from collections import Counter
import math
import numpy as np


def read_mesh(path):
    lines = path.read_text().splitlines()
    if 'nodes' in lines:
        raise ValueError('Exterior extrusion expects the linear legacy EM geometry')
    v = lines.index('vertices')
    count = int(lines[v+1])
    if int(lines[v+2]) != 2:
        raise ValueError('Expected two-dimensional EM vertices')
    vertices = [list(map(float, row.split())) for row in lines[v+3:v+3+count]]
    e = lines.index('elements')
    elements = []
    for row in lines[e+2:e+2+int(lines[e+1])]:
        data = list(map(int, row.split()))
        if data[1] not in (2, 3):
            raise ValueError('Exterior extrusion supports triangle/quad interiors')
        elements.append(dict(attribute=data[0], geometry=data[1], vertices=data[2:]))
    b = lines.index('boundary')
    boundary = []
    for row in lines[b+2:b+2+int(lines[b+1])]:
        data = list(map(int, row.split()))
        if data[1] != 1 or len(data) != 4:
            raise ValueError('Expected segment boundary elements')
        boundary.append(dict(attribute=data[0], vertices=data[2:]))
    return dict(vertices=vertices, elements=elements, boundary=boundary)


def levels(begin, end, spacing, growth):
    distance = abs(end-begin)
    if distance == 0:
        return []
    if not all(math.isfinite(v) for v in (begin, end, spacing, growth)) or spacing <= 0 or growth < 1:
        raise ValueError('Grading requires finite extents, positive spacing and growth >=1')
    count = math.ceil(distance/spacing) if growth == 1 else math.ceil(math.log1p(distance*(growth-1)/spacing)/math.log(growth))
    widths = spacing * growth**np.arange(count)
    fractions = np.cumsum(widths)/widths.sum()
    result = (begin+(end-begin)*fractions).tolist()
    result[-1] = end
    return result


def extend(mesh, extent, spacing, growth, tolerance):
    vertices = [list(p) for p in mesh['vertices']]
    elements = [dict(attribute=e['attribute'], geometry=e['geometry'], vertices=list(e['vertices']))
                for e in mesh['elements']]
    boundary = [dict(attribute=b['attribute'], vertices=list(b['vertices'])) for b in mesh['boundary']]
    original_vertices, original_elements = len(vertices), len(elements)
    bounds = np.asarray(vertices)
    old_left, old_right = float(bounds[:, 0].min()), float(bounds[:, 0].max())
    old_radius = float(bounds[:, 1].max())
    left, right, radius = extent['left'], extent['downstream'], extent['radius']
    if not all(math.isfinite(v) for v in (left, right, radius)):
        raise ValueError('EM extents must be finite')
    if left > old_left+tolerance or right < old_right-tolerance or radius < old_radius-tolerance:
        raise ValueError('Exterior extrusion cannot shrink or remesh the original domain')
    if abs(bounds[:, 1].min()) > tolerance:
        raise ValueError('Expected an axis-touching EM domain')
    left = old_left if abs(left-old_left) <= tolerance else left
    right = old_right if abs(right-old_right) <= tolerance else right
    radius = old_radius if abs(radius-old_radius) <= tolerance else radius

    def strip(coordinate, begin, end, direction):
        nonlocal boundary
        if begin == end:
            return
        faces = [b for b in boundary if all(abs(vertices[v][coordinate]-begin) <= tolerance for v in b['vertices'])]
        ids = sorted({v for b in faces for v in b['vertices']}, key=lambda v: vertices[v][1-coordinate])
        expected = {tuple(sorted(edge)) for edge in zip(ids, ids[1:])}
        actual = {tuple(sorted(b['vertices'])) for b in faces}
        if len(ids) < 2 or expected != actual:
            raise ValueError('Extruded side must be one complete conforming boundary chain')
        tags = {b['attribute'] for b in faces}
        if len(tags) != 1:
            raise ValueError('Expected a single computational boundary tag per side')
        tag = tags.pop()
        boundary = [b for b in boundary if b not in faces]
        # End-cap tags are copied from adjacent computational sides. The axis
        # continuation keeps the existing background-axis label at the corner.
        def cap_tag(vertex):
            adjacent = [b['attribute'] for b in boundary if vertex in b['vertices']]
            if not adjacent:
                raise ValueError('Exterior corner has no neighboring boundary')
            return adjacent[0]
        first_tag, last_tag = cap_tag(ids[0]), cap_tag(ids[-1])
        for value in levels(begin, end, spacing, growth):
            new_ids = []
            for index in ids:
                point = list(vertices[index])
                point[coordinate] = value
                new_ids.append(len(vertices))
                vertices.append(point)
            for i in range(len(ids)-1):
                cell = [ids[i], ids[i+1], new_ids[i+1], new_ids[i]]
                if direction == 'right':
                    cell.reverse()
                elements.append(dict(attribute=2, geometry=3, vertices=cell))
            boundary.append(dict(attribute=first_tag, vertices=[ids[0], new_ids[0]]))
            boundary.append(dict(attribute=last_tag, vertices=[ids[-1], new_ids[-1]]))
            ids = new_ids
        boundary.extend(dict(attribute=tag, vertices=[a, b]) for a, b in zip(ids, ids[1:]))

    strip(1, old_radius, radius, 'top')
    strip(0, old_left, left, 'left')
    strip(0, old_right, right, 'right')
    points = np.asarray(vertices)
    counts = Counter(tuple(sorted((a, b))) for cell in elements
                     for a, b in zip(cell['vertices'], cell['vertices'][1:]+cell['vertices'][:1]))
    if any(count > 2 for count in counts.values()):
        raise ValueError('Extrusion created nonmanifold edges')
    actual_boundary = {edge for edge, count in counts.items() if count == 1}
    supplied_boundary = {tuple(sorted(b['vertices'])) for b in boundary}
    if actual_boundary != supplied_boundary:
        raise ValueError('Extrusion boundary does not match actual exterior faces')
    area = 0.
    for cell in elements:
        xy = points[cell['vertices']]
        signed = float(np.sum(xy[:, 0]*np.roll(xy[:, 1], -1)-xy[:, 1]*np.roll(xy[:, 0], -1))/2)
        if signed <= 0:
            raise ValueError('Extrusion has a nonpositive oriented element')
        area += signed
    expected_area = (right-left)*radius
    if abs(area-expected_area) > 1e-10*expected_area:
        raise ValueError('Extended cells do not cover the requested rectangle')
    if vertices[:original_vertices] != mesh['vertices'] or elements[:original_elements] != mesh['elements']:
        raise AssertionError('Original interior vertices/elements changed')
    report = dict(original_elements=original_elements, added_elements=len(elements)-original_elements,
                  original_vertices=original_vertices, added_vertices=len(vertices)-original_vertices,
                  bounds_zr=[left, right, 0., radius], original_interior_unchanged=True,
                  area_m2=area, spacing_m=spacing, growth=growth)
    return dict(vertices=vertices, elements=elements, boundary=boundary), report


def write_mesh(path, mesh):
    with path.open('w') as stream:
        stream.write('MFEM mesh v1.0\n\ndimension\n2\n\nelements\n'+str(len(mesh['elements']))+'\n')
        for e in mesh['elements']:
            stream.write(' '.join(map(str,[e['attribute'],e['geometry'],*e['vertices']]))+'\n')
        stream.write('\nboundary\n'+str(len(mesh['boundary']))+'\n')
        for b in mesh['boundary']:
            stream.write(' '.join(map(str,[b['attribute'],1,*b['vertices']]))+'\n')
        stream.write('\nvertices\n'+str(len(mesh['vertices']))+'\n2\n')
        for z,r in mesh['vertices']:
            stream.write(f'{z:.17g} {r:.17g}\n')
