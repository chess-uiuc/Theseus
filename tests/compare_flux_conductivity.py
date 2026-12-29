"""Compare physical per-cell material nodes across MPI layouts, retaining DG traces."""
import csv
import json
import math
import sys
from pathlib import Path


def rows(path, required):
    with path.open() as stream:
        reader = csv.DictReader(stream)
        if not reader.fieldnames or not set(required).issubset(reader.fieldnames):
            raise ValueError(f'Missing required columns in {path}')
        for row in reader:
            if None in row or any(value is None for value in row.values()):
                raise ValueError(f'CSV row/header column counts differ in {path}')
            if not all(math.isfinite(float(value)) for value in row.values()):
                raise ValueError(f'Nonfinite data in {path}')
            yield row


def load(directory):
    values = {}
    for path in sorted(Path(directory).glob('conductivity-points-*.csv')):
        for row in rows(path, ['table', 'geometry', 'ownership', 'update', 'attribute',
                               'cell_z', 'cell_r', 'z', 'r', 'actual_sigma']):
            key = tuple(int(row[k]) for k in ['table', 'geometry', 'ownership', 'update', 'attribute'])
            key += tuple(round(float(row[k]), 12) for k in ['cell_z', 'cell_r', 'z', 'r'])
            if key in values:
                raise ValueError(f'Duplicate physical material node {key}')
            values[key] = float(row['actual_sigma'])
    if not values:
        raise ValueError('No conductivity data')
    return values


def budgets(directory):
    result = {}
    for row in rows(Path(directory) / 'conductivity-summary.csv',
                    ['table', 'geometry', 'ownership', 'update', 'heat_W', 'axial_N', 'radial_N']):
        key = tuple(int(row[k]) for k in ['table', 'geometry', 'ownership', 'update'])
        if key in result:
            raise ValueError(f'Duplicate source-budget case {key}')
        result[key] = row
    if not result:
        raise ValueError('No source budgets')
    return result


def compare(first, second):
    a, b = map(load, [first, second])
    if a.keys() != b.keys():
        raise ValueError('MPI physical material nodes differ')
    maximum = 0
    fraction = 0
    for key, value in a.items():
        error = abs(value - b[key])
        maximum = max(maximum, error)
        fraction = max(fraction, error / (1e-10 + 1e-8 * abs(value)))
    if fraction > 1:
        raise ValueError(f'MPI conductivity differs: allowance fraction {fraction}')
    sa, sb = map(budgets, [first, second])
    if sa.keys() != sb.keys():
        raise ValueError('MPI source-budget cases differ')
    source_fraction = 0
    for key, row in sa.items():
        for field in ['heat_W', 'axial_N', 'radial_N']:
            x, y = float(row[field]), float(sb[key][field])
            source_fraction = max(source_fraction, abs(x-y)/(1e-10+1e-8*abs(x)))
    if source_fraction > 1:
        raise ValueError(f'MPI sources differ: allowance fraction {source_fraction}')
    return {'samples_per_run': len(a), 'maximum_sigma_difference': maximum,
            'maximum_sigma_fraction': fraction, 'maximum_source_fraction': source_fraction}


if __name__ == '__main__':
    print(json.dumps(compare(*sys.argv[1:]), indent=2))
