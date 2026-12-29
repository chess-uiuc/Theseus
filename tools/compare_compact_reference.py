#!/usr/bin/env python3
"""Compare compact receiver rates with an independently linked committed CPU executable."""
import argparse
import json
from pathlib import Path
import struct
import numpy as np


def read(path):
    raw=path.read_bytes()
    count=struct.unpack('=Q',raw[:8])[0]
    if len(raw)!=8+8*count:
        raise ValueError(f'Invalid reference payload: {path}')
    return np.frombuffer(raw,dtype=np.float64,offset=8,count=count)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--reference',type=Path,required=True)
    parser.add_argument('--build',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    rows=[]
    for folder in sorted(args.reference.glob('*-*')):
        if not folder.is_dir():
            continue
        parts=folder.name.split('-')
        if len(parts)!=2 or parts[0] not in ('small','px'):
            continue
        kind,ranks=parts
        directory=args.build/'tests'/f'{"px-" if kind=="px" else ""}compact-exchange-{ranks}rank'
        files=sorted(folder.glob('*.bin'))
        if not files:
            raise ValueError(f'Missing committed reference files: {folder}')
        for path in files:
            expected=read(path)
            actual=read(directory/path.name)
            if actual.shape!=expected.shape:
                raise ValueError(f'Receiver ownership/shape differs: {path.name}')
            if not np.isfinite(actual).all() or not np.isfinite(expected).all():
                raise ValueError('Nonfinite reference or compact receiver')
            error=np.abs(actual-expected)
            fraction=error/(1e-12+1e-8*np.abs(expected))
            rows.append(dict(case=kind,ranks=int(ranks),file=path.name,values=len(actual),
                             maximum_difference=float(error.max(initial=0)),
                             maximum_fraction_of_limit=float(fraction.max(initial=0)),
                             byte_identical=path.read_bytes()==(directory/path.name).read_bytes()))
    if not rows:
        raise ValueError('No committed-reference comparisons were made')
    passed=all(row['maximum_fraction_of_limit']<=1 for row in rows)
    result=dict(status='PASS' if passed else 'FAIL',comparisons=rows,
                absolute_tolerance=1e-12,relative_tolerance=1e-8)
    args.output.write_text(json.dumps(result,indent=2)+'\n')
    if not passed:
        raise AssertionError('Compact rates differ from the committed CPU reference')
    print(f'PASS: {len(rows)} committed-reference comparisons; max difference '+str(max(row['maximum_difference'] for row in rows)))


if __name__=='__main__':
    main()
