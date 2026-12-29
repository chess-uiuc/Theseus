#!/usr/bin/env python3
"""Generate the declared PX EM study roots without changing fluid geometry."""
import argparse
import json
from pathlib import Path
import subprocess
import sys


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source',type=Path,required=True)
    parser.add_argument('--mesh-tool',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--study',type=Path,required=True)
    parser.add_argument('--case',help='Generate one case ID; omit to generate the complete matrix')
    args=parser.parse_args()
    study=json.loads(args.study.read_text())
    fluid=args.source/'TestCases/Axisymmetric/NavierStokes/PXChamber/CouplingDomain/full-device-coarse-fluid-q3.mesh'
    args.output.mkdir(parents=True,exist_ok=True)
    records=[]
    cases=[case for case in study['cases'] if args.case is None or case['id']==args.case]
    if not cases:
        parser.error('Unknown study case ID')
    for case in cases:
        target=args.output/case['id']
        command=[sys.executable,str(args.source/'tools/build_px_coupling_domain.py'),
                 '--fluid-mesh',str(fluid),'--mesh-tool',str(args.mesh_tool),'--output',str(target)]
        for option in ('left','radius','downstream','spacing'):
            command.extend(['--'+option,str(case[option])])
        target.mkdir(parents=True,exist_ok=True)
        with (target/'generation.log').open('w') as log:
            result=subprocess.run(command,stdout=log,stderr=subprocess.STDOUT)
        if result.returncode:
            raise RuntimeError(f'{case["id"]}: generation failed; see {target/"generation.log"}')
        records.append(json.loads((target/'generation.json').read_text()))
        print('Generated',case['id'],flush=True)
    if len({record['fluid_sha256'] for record in records})!=1:
        raise AssertionError('Study cases changed the source fluid mesh')
    summary=args.output/(f'generation-{args.case}.json' if args.case else 'generation-summary.json')
    summary.write_text(json.dumps(records,indent=2)+'\n')


if __name__=='__main__':
    main()
