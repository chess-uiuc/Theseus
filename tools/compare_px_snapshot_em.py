#!/usr/bin/env python3
"""Compare frozen-PX EM sources under legacy-domain mesh refinement and MPI."""
import argparse
import json
from pathlib import Path
import sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'tests'))
from compare_px_em_study import load_mode,compare_samples


def difference(before,after,settings):
    results={}
    a=json.loads((before/'summary.json').read_text());b=json.loads((after/'summary.json').read_text())
    for mode in ('current','power'):
        fields=compare_samples(load_mode(before,mode),load_mode(after,mode),settings['physical_sample_match_m'])
        scalar='power_W' if mode=='current' else 'coil_current_A'
        fields['power' if mode=='current' else 'current']=abs(a['modes'][mode][scalar]/b['modes'][mode][scalar]-1)
        results[mode]=fields
    return results


def evaluate(directory,study):
    settings=study['em']
    cases=settings['cases']
    pairs=[]
    for before,after in zip(cases,cases[1:]):
        metrics=difference(directory/before['id']/'solution',directory/after['id']/'solution',settings)
        maximum=max(value for fields in metrics.values() for value in fields.values())
        pairs.append(dict(earlier=before['id'],later=after['id'],metrics=metrics,
                          maximum_relative_change=maximum,status='PASS' if maximum<=settings['relative_change'] else 'FAIL'))
    control=cases[0]['id']
    mpi=difference(directory/control/'solution',directory/control/'solution-mpi2',settings)
    mpi_max=max(value for fields in mpi.values() for value in fields.values())
    final=json.loads((directory/cases[-1]['id']/'solution/summary.json').read_text())
    material=max(mode['material_projection_L2_error'] for mode in final['modes'].values())
    material_limit=study['acceptance']['conductivity_relative_L2_error']
    return dict(status='PASS' if pairs[-1]['status']=='PASS' and mpi_max<=settings['relative_partition_agreement'] and material<=material_limit else 'FAIL',
                mesh_pairs=pairs,relative_change_limit=settings['relative_change'],
                partition=dict(maximum_relative_difference=mpi_max,metrics=mpi,status='PASS' if mpi_max<=settings['relative_partition_agreement'] else 'FAIL'),
                final_material_projection=dict(relative_L2_error=material,limit=material_limit,status='PASS' if material<=material_limit else 'FAIL'),
                domain_sensitivity='NOT TESTED: this compares mesh resolution on the unchanged legacy domain')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--directory',type=Path,required=True)
    parser.add_argument('--study',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    result=evaluate(args.directory,json.loads(args.study.read_text()))
    args.output.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(json.dumps(result,indent=2))
    if result['status']!='PASS':
        raise AssertionError('Snapshot EM mesh/material/MPI requirements failed; see recorded metrics')


if __name__=='__main__':main()
