"""Diagnose exact frozen joint pool with qualified projection and overlap code."""
from __future__ import annotations
import hashlib
import json
from pathlib import Path
import sys
import numpy as np
from scipy.special import logsumexp

BASE = Path(__file__).resolve().parent
ANALYSIS = BASE.parent
RELEASE = ANALYSIS / 'expanded_joint_collection_20261130/release03'
sys.path.insert(0, str(RELEASE / 'source/src'))
sys.path.insert(0, str(RELEASE / 'source/scripts'))
from nyl12_covalent.relay_pooled_estimator import make_projections, point


def write(name: str, data: dict) -> None:
    """Write one deterministic derived evidence record."""
    (BASE / name).write_text(json.dumps(data, indent=2, allow_nan=False) + '\n')


def main() -> None:
    """Analyze the unchanged post-burn chronology and weighted late geometry."""
    pool = ANALYSIS / 'expanded_joint_collection_20261130/returned03/checkpoints/final192_all_eligible'
    sources = json.loads((pool / 'canonical_sources.json').read_text())
    with np.load(pool / 'pool.npz') as f:
        q, counts, lw = f['q'], f['counts'], f['logweights']
    states = sources['states']
    edges = np.r_[0, np.cumsum(counts)].astype(int)
    ids = np.repeat(np.arange(len(states)), counts)
    s = make_projections(q, sources['config'])['BGP']['values']
    result = {'pool_sha256': hashlib.sha256((pool / 'pool.npz').read_bytes()).hexdigest(), 'states': len(states), 'frames':len(q), 'bins':[], 'late_histories':[]}
    for lo in (0.675, 0.75, 0.775):
        sel = np.flatnonzero((s >= lo) & (s < lo + 0.025))
        w = np.exp(lw[sel] - logsumexp(lw[sel]))
        top = np.argsort(w)[-12:][::-1]
        rows=[]
        for rank in top:
            i=int(sel[rank]); state=states[ids[i]]
            delta=q[i]-np.array([0.,0.,0.])
            nearest=[]
            for j,t in enumerate(states):
                bias=t['bias']; jj=[('q_acyl','q_act','q_del').index(k) for k in bias['feature_names']]
                d=q[i,jj]-np.array(bias['centers_A'])
                nearest.append((float(np.sum(np.array(bias['force_constants'])*d*d)),j))
            nearest.sort()
            rows.append({'global_row':i,'local_retained_row':i-int(edges[ids[i]]),'state':state['state_id'],'q_A':q[i].tolist(),'fraction':float(w[rank]),'nearest_biases':[{'id':states[j]['state_id'],'bias_energy_kcal':e} for e,j in nearest[:4]]})
        result['bins'].append({'center':lo+0.0125,'count':len(sel),'ESS':float(1/np.sum(w*w)),'weighted_q_A':(w[:,None]*q[sel]).sum(0).tolist(),'top':rows})
    for j,state in enumerate(states):
        if not ('late' in state['state_id'] or 'expanded_joint' in state['state_id']):
            continue
        a=q[edges[j]:edges[j+1]]
        near=np.max(np.abs(a[:,None,:]-np.array([r['weighted_q_A'] for r in result['bins'][1:]])[None,:,:]),axis=2)
        result['late_histories'].append({'id':state['state_id'],'count':len(a),'bias':state['bias'],'mean_q_A':a.mean(0).tolist(),'min_q_A':a.min(0).tolist(),'max_q_A':a.max(0).tolist(),'late_bin_counts':[int(np.sum((s[edges[j]:edges[j+1]]>=lo)&(s[edges[j]:edges[j+1]]<lo+.025))) for lo in (.75,.775)],'frames_within_0p2A_of_weighted_modes':np.sum(near<.2,axis=0).tolist(),'half_mean_drift_A':(a[len(a)//2:].mean(0)-a[:len(a)//2].mean(0)).tolist()})
    write('joint_support.json', result)
    if '--halves' in sys.argv:
        for name, part in [('early',0),('late',1)]:
            ii=np.concatenate([np.arange(edges[j]+(0 if part==0 else counts[j]//2),edges[j]+(counts[j]//2 if part==0 else counts[j])) for j in range(len(states))]).astype(int)
            data={'q':q[ii], 'counts':counts//2, 'states':states,'config':sources['config'], 'bootstrap_eligible':False}
            report,_,_,_=point(data)
            write(name+'_half.json',report)


if __name__ == '__main__':
    main()
