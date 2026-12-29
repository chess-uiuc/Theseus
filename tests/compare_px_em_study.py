#!/usr/bin/env python3
"""Read physical EM samples and enforce the declared final-pair convergence goal."""
import argparse
import json
from pathlib import Path
import numpy as np

COLUMNS=['element','point','z','r','weight','Er','Ei','Bzr','Brr','Bzi','Bri','Q','fz','fr']
FIELDS={'E':[5,6],'B':[7,8,9,10],'heating':[11],'force':[12,13]}


def read_samples(path):
    with path.open('rb') as stream:
        header=json.loads(stream.readline())
        payload=stream.read()
    if header.get('format_version')!=1 or header.get('columns')!=COLUMNS or header.get('dtype') not in ('<f8','>f8'):
        raise AssertionError(f'Invalid EM sample header: {path}')
    values=np.frombuffer(payload,dtype=header['dtype'])
    if header.get('rows',-1)*len(COLUMNS)!=values.size:
        raise AssertionError('Truncated or oversized EM sample payload')
    values=values.reshape((-1,len(COLUMNS)))
    if not np.isfinite(values).all() or (values[:,4]<=0).any():
        raise AssertionError('EM samples must have finite values and positive physical weights')
    keys=values[:,:2]
    if (keys!=np.floor(keys)).any() or (keys<0).any() or len(np.unique(keys,axis=0))!=len(keys):
        raise AssertionError('EM samples have invalid or duplicate element/point IDs')
    return values[np.lexsort((values[:,1],values[:,0]))]


def load_mode(directory,mode):
    arrays=[read_samples(path) for path in sorted(directory.glob(f'{mode}-rank-*.samples'))]
    if not arrays:
        raise AssertionError(f'Missing {mode} EM samples in {directory}')
    values=np.concatenate(arrays)
    order=np.lexsort((values[:,1],values[:,0]))
    values=values[order]
    if len(values)==0:
        raise AssertionError("No active physical samples across study ranks")
    if len(np.unique(values[:,:2],axis=0))!=len(values):
        raise AssertionError('Duplicate study samples across ranks')
    return values


def compare_samples(earlier,later,position_tolerance):
    if len(earlier)==0:
        raise AssertionError("A physical comparison needs nonempty samples")
    if earlier.shape!=later.shape or not np.array_equal(earlier[:,:2],later[:,:2]):
        raise AssertionError('Study comparisons require the same original fluid elements and reference points')
    if np.max(np.abs(earlier[:,2:4]-later[:,2:4]))>position_tolerance:
        raise AssertionError('Study physical samples moved between cases')
    if not np.allclose(earlier[:,4],later[:,4],rtol=1e-12,atol=1e-30):
        raise AssertionError('Study physical volume weights changed')
    weight=later[:,4]
    metrics={}
    for name,columns in FIELDS.items():
        reference=later[:,columns]
        difference=earlier[:,columns]-reference
        numerator=np.sum(weight*np.sum(difference*difference,axis=1))
        denominator=np.sum(weight*np.sum(reference*reference,axis=1))
        if denominator==0:
            if numerator!=0:
                raise AssertionError(f'Nonzero {name} difference against a zero reference field')
            metrics[name]=0.
        else:
            metrics[name]=float(np.sqrt(numerator/denominator))
    return metrics


def evaluate(directory,study):
    results={}
    for sequence,ids in study['sequences'].items():
        pairs=[]
        for earlier,later in zip(ids,ids[1:]):
            before=json.loads((directory/earlier/'solution/summary.json').read_text())
            after=json.loads((directory/later/'solution/summary.json').read_text())
            metrics={}
            for mode in ('current','power'):
                a=load_mode(directory/earlier/'solution',mode)
                b=load_mode(directory/later/'solution',mode)
                fields=compare_samples(a,b,study['acceptance']['physical_sample_match_m'])
                scalar='power_W' if mode=='current' else 'coil_current_A'
                expected=after['modes'][mode][scalar]
                if expected==0:
                    raise AssertionError('A nonzero current/power reference is required for this study')
                fields['power' if mode=='current' else 'current']=abs(before['modes'][mode][scalar]/expected-1)
                metrics[mode]=fields
            pairs.append(dict(earlier=earlier,later=later,metrics=metrics))
        final=pairs[-1]
        largest=max(value for mode in final['metrics'].values() for value in mode.values())
        results[sequence]=dict(pairs=pairs,acceptance_pair=[final['earlier'],final['later']],
                               maximum_final_relative_change=largest,
                               status='PASS' if largest<=study['acceptance']['relative_change'] else 'FAIL')
    control=study['mpi_control_case']
    serial=json.loads((directory/control/'solution/summary.json').read_text())
    parallel=json.loads((directory/(control+'-mpi2')/'solution/summary.json').read_text())
    partition={}
    for mode in ('current','power'):
        fields=compare_samples(load_mode(directory/control/'solution',mode),
                               load_mode(directory/(control+'-mpi2')/'solution',mode),
                               study['acceptance']['physical_sample_match_m'])
        for scalar in ('power_W','coil_current_A'):
            fields[scalar]=abs(serial['modes'][mode][scalar]/parallel['modes'][mode][scalar]-1)
        partition[mode]=fields
    partition_max=max(value for fields in partition.values() for value in fields.values())
    partition_result=dict(metrics=partition,maximum_relative_difference=partition_max,
                          status='PASS' if partition_max<=study['acceptance']['relative_partition_agreement'] else 'FAIL')
    return dict(status='PASS' if all(row['status']=='PASS' for row in results.values()) and partition_result['status']=='PASS' else 'FAIL',
                relative_change_limit=study['acceptance']['relative_change'],sequences=results,partition=partition_result)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--directory',type=Path,required=True)
    parser.add_argument('--study',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    result=evaluate(args.directory,json.loads(args.study.read_text()))
    args.output.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    for name,row in result['sequences'].items():
        print(f'{name}: {row["status"]}; largest final-pair change {100*row["maximum_final_relative_change"]:.6g}%')
    if result['status']!='PASS':
        raise AssertionError('PX EM convergence requirements failed; see the recorded metrics')


if __name__=='__main__':
    main()
