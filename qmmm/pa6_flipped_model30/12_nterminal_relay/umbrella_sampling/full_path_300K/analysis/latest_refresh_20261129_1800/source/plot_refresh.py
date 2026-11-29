"""Publish unsmoothed conditional relay PMF and weight support diagnostics."""
from __future__ import annotations

from collections import Counter
from pathlib import Path

import numpy as np
from matplotlib import pyplot as plt
from nyl12_covalent.relay_pooled_analysis import write

WORK = Path(__file__).resolve().parent.parent


def publish(report: dict, definitions: dict, data: dict) -> None:
    """Publish the exact fitted grid without smoothing or stale uncertainty."""
    edges = definitions['hard']['edges']
    s = (edges[:-1] + edges[1:]) / 2
    p = report['projections']['hard']
    pmf = np.asarray(p['pmf'],float)
    fig, axes = plt.subplots(2,1,figsize=(10,7),sharex=True,constrained_layout=True,gridspec_kw={'height_ratios':[3,1]})
    axes[0].plot(s,pmf,color='#274b8b',lw=1.7)
    axes[0].set(ylabel='ΔF (kcal mol⁻¹)',title='Updated relay PMF — all 146 accepted histories')
    axes[0].text(.02,.97,'Point estimate; CI unavailable: one retained 5 ps block/new history\nSampling convergence unresolved',transform=axes[0].transAxes,va='top',fontsize=10)
    axes[1].semilogy(s,np.asarray(p['ESS'],float),color='#274b8b',label='Kish weight ESS')
    axes[1].set(xlabel='Hard progress s (unchanged projection)',ylabel='Weight ESS')
    axes[1].legend(loc='upper right')
    for v in [.16,.26,.5375,.6875,.76]:
        for ax in axes:
            ax.axvline(v,color='.7',lw=.7,ls=':')
    fig.suptitle(f"Main 100 ps; all supplemental cohorts; {len(data['q']):,} retained frames\nInitial 5 ps production discarded once per history; native two-CV bias; no smoothing",fontsize=10)
    for ext in ('png','pdf'):
        fig.savefig(WORK/f'relay_pmf_all_supplemental_20261129.{ext}',dpi=180)
    plt.close(fig)
    support=[]
    for target in [.16,.26,.5375,.6875,.76]:
        i=int(np.argmin(abs(s-target)))
        support.append(dict(requested_s=target,bin_center=float(s[i]),pmf_kcal_mol=p['pmf'][i],weight_ess=p['ESS'][i],raw_frames=p['counts'][i],maximum_frame_weight_fraction=p['maximum_frame_weight_fraction'][i]))
    groups = {}
    for state in data['states']:
        group=state['group']
        g=groups.setdefault(group,dict(histories=0,production_ps=0,retained_ps=0,horizons_ps=[]))
        g['histories']+=1
        g['production_ps']+=state['production_horizon_ps']
        g['retained_ps']+=state['production_horizon_ps']-5
        g['horizons_ps'].append(state['production_horizon_ps'])
    for g in groups.values():
        g['horizon_counts'] = dict(Counter(g.pop('horizons_ps')))
    write(WORK/'summary.json',dict(maximum_kcal_mol=float(np.nanmax(pmf)),maximum_s=float(s[np.nanargmax(pmf)]),reference_s=.0125,connected=report['connected'],support=support,groups=groups,sampling_converged=False,conditional_ci='unavailable until each new history retains two5ps blocks'))
