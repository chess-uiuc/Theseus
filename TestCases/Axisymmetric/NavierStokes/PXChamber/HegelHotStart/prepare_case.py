#!/usr/bin/env python3
"""Prepare optional Hegel/resting initial conditions on the shared PX parent mesh."""
import argparse
import json
from pathlib import Path
import subprocess
import sys


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--build',type=Path,required=True)
    parser.add_argument('--snapshot',type=Path)
    parser.add_argument('--fluid-mesh',type=Path)
    parser.add_argument('--database',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--settings',type=Path)
    parser.add_argument('--initialization',choices=['both','hegel','resting','hegel-prepared'],default='resting')
    args=parser.parse_args()
    case=Path(__file__).resolve().parent
    source=case.parents[4]
    output=args.output.resolve();output.mkdir(parents=True,exist_ok=True)
    build=args.build.resolve()
    if args.initialization in ['both','hegel'] and args.snapshot is None:
        parser.error('--snapshot is required for Hegel initialization')
    if args.initialization=='hegel-prepared':
        for name in ['domain/px-shared-root-q3.mesh','initial-state.json']:
            if not (output/name).is_file():
                raise ValueError('Missing prepared example input: '+name)
    else:
        subprocess.run([sys.executable,str(source/'tools/build_px_coupling_domain.py'),
                    '--fluid-mesh',str((args.fluid_mesh or case.parent/'CouplingDomain/full-device-coarse-fluid-q3.mesh').resolve()),
                        '--mesh-tool',str(build/'px_coupling_mesh'),'--output',str(output/'domain')],check=True)
    names=['config-resting.json']
    if args.initialization!='resting': names.append('config-hegel.json')
    for name in names:
        config=json.loads((case/name).read_text())
        runtime=config['runTime'];runtime['mesh_file']='domain/px-shared-root-q3.mesh'
        runtime['database_path']=str(args.database.resolve())
        (output/name).write_text(json.dumps(config,indent=2)+'\n')
    if args.initialization in ['both','hegel']:
        subprocess.run([str(build/'initial_state_nodes'),str(output/'domain/px-shared-root-q3.mesh'),
                        str(output/'config-hegel.json'),str(output/'target-nodes.json')],check=True)
        subprocess.run([sys.executable,str(source/'tools/prepare_hegel_initial_state.py'),
                        '--snapshot',str(args.snapshot.resolve()),'--target',str(output/'target-nodes.json'),
                        '--settings',str((args.settings or case/'mapping.json').resolve()),
                        '--output',str(output)],check=True)
    print('Prepared optional initial conditions in',output)


if __name__=='__main__':main()
