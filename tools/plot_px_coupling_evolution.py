#!/usr/bin/env python3
"""Plot measured full-device PX refresh, energy and restart verification."""
import argparse
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--results',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    data=json.loads(args.results.read_text())
    power=data.get('records',[{'target_power_W':80000}])[0]['target_power_W']
    args.output.mkdir(parents=True,exist_ok=True)
    fig,axes=plt.subplots(2,2,figsize=(12,8))
    for ranks in sorted({row['ranks'] for row in data.get('evolution',[])}):
        rows=[r for r in data['evolution'] if r['ranks']==ranks]
        times=[r['time']*1e9 for r in rows]
        axes[0,0].plot(times,[r['energy_gain_J']*1e3 for r in rows],label=f'{ranks} rank(s): solver')
        axes[0,1].plot(times,[r['energy_error_J'] for r in rows],label=f'{ranks} rank(s)')
        events=[r for r in data.get('refreshes',[]) if r['ranks']==ranks and r['rank']==0]
        axes[1,0].plot([r['time']*1e9 for r in events],[r['power_W']/1e3 for r in events],
                       marker='o',label=f'{ranks} rank(s): EM refresh')
        restart=[r for r in data.get('restarts',[]) if r['ranks']==ranks]
        axes[1,1].plot([r['time']*1e9 for r in restart],
                       [r['maximum_state_difference'] for r in restart],marker='.',label=f'{ranks} rank(s): state')
        axes[1,1].plot([r['time']*1e9 for r in restart],
                       [r['maximum_source_difference'] for r in restart],ls='--',label=f'{ranks} rank(s): sources')
    rows=data.get('evolution',[])
    if rows:
        sample=[r for r in rows if r['ranks']==rows[0]['ranks']]
        times=[r['time']*1e9 for r in sample]
        axes[0,0].plot(times,[r['expected_gain_J']*1e3 for r in sample],'k--',label=f'Expected: {power/1000:g} kW × elapsed time')
        axes[0,1].plot(times,[1e-9+1e-8*abs(r['expected_gain_J']) for r in sample],'k--',label='Maximum allowed error')
    axes[0,0].set(ylabel='Fluid energy gain [mJ]',title='Does deposited EM power enter fluid total energy?')
    axes[0,1].set(ylabel='Absolute energy error [J]',title='Measured error versus the declared limit')
    axes[0,1].set_yscale('symlog',linthresh=1e-13)
    axes[1,0].axhline(power/1000,color='black',ls='--',label=f'Required: {power/1000:g} kW')
    axes[1,0].set(ylabel='Absorbed plasma power [kW]',title='Each refresh must deliver the configured power',ylim=(0,power/1000*1.1))
    axes[1,0].ticklabel_format(axis='y',style='plain',useOffset=False)
    axes[1,1].set(ylabel='Maximum absolute difference',title='Restart versus uninterrupted: required exactly zero')
    if data.get('dt'):
        for ax in axes.ravel():
            ax.axvline(data['restart_cycle']*data['dt']*1e9,color='gray',ls=':',label='Restart checkpoint')
    for ax in axes.ravel():
        ax.set_xlabel('Simulated time [ns]')
        ax.grid(alpha=.2)
        ax.legend(fontsize=7)
    fig.suptitle(f"Full-device PX coupling mechanics: {data['status']}\nClosed software case; not a physically developed torch flow")
    fig.tight_layout()
    fig.savefig(args.output/'px-coupling-evolution.png',dpi=180)
    plt.close(fig)
    fig,axes=plt.subplots(1,2,figsize=(11,4))
    for ranks in sorted({row['ranks'] for row in data.get('refreshes',[])}):
        rows=[row for row in data['refreshes'] if row['ranks']==ranks]
        times=sorted({row['time'] for row in rows})
        minima=[min(row['minimum_conductivity'] for row in rows if row['time']==time and row['conductivity_samples']>0) for time in times]
        maxima=[max(row['maximum_conductivity'] for row in rows if row['time']==time) for time in times]
        current=[next(row['coil_current_A'] for row in rows if row['time']==time) for time in times]
        ns=[time*1e9 for time in times]
        axes[0].plot(ns,minima,marker='o',label=f'{ranks} rank(s): minimum')
        axes[0].plot(ns,maxima,marker='x',ls='--',label=f'{ranks} rank(s): maximum')
        axes[1].plot(ns,current,marker='o',label=f'{ranks} rank(s)')
    axes[0].set(ylabel='Electrical conductivity [S/m]',title='LTE conductivity sampled at each EM refresh')
    axes[1].set(ylabel='Signed peak coil current [A]',title='Current required for the configured absorbed power')
    for ax in axes:
        ax.set_xlabel('Simulated time [ns]')
        ax.ticklabel_format(axis='y',style='plain',useOffset=False)
        ax.grid(alpha=.2)
        ax.legend(fontsize=8)
    fig.suptitle(f"Measured full-device conductivity/current response: {data['status']}")
    fig.tight_layout()
    fig.savefig(args.output/'px-coupling-material-response.png',dpi=180)
    plt.close(fig)


if __name__=='__main__':
    main()
