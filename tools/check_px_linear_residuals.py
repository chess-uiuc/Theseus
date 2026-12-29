#!/usr/bin/env python3
"""Require the independently recomputed residual to meet the requested tolerance."""
import argparse
import json
import math
from pathlib import Path


def check(report):
    names = ('absolute_residual', 'relative_residual', 'absolute_tolerance', 'relative_tolerance')
    if any(not math.isfinite(report[name]) or report[name] < 0 for name in names):
        return False
    return bool(report['converged'] and
                (report['absolute_residual'] <= report['absolute_tolerance'] or
                 report['relative_residual'] <= report['relative_tolerance']))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--directory', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    records = {}
    for mode in ('current', 'power'):
        path = args.directory/f'{mode}-linear-solve.json'
        report = json.loads(path.read_text())
        records[mode] = dict(report=report, status='PASS' if check(report) else 'FAIL')
    result = dict(status='PASS' if all(r['status']=='PASS' for r in records.values()) else 'FAIL',
                  modes=records, note='Uses recomputed residual, not only the iterative solver convergence flag. Either requested absolute or requested relative criterion must be met.')
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    print(json.dumps(result, indent=2))
    if result['status'] != 'PASS':
        raise AssertionError('Recomputed linear residual exceeds the requested convergence tolerance')


if __name__ == '__main__':
    main()
