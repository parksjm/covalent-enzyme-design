"""Exact latest-pool BGP endpoint and early-rise diagnostic, without MD or refits."""
from __future__ import annotations

import csv
import json
import logging
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / 'source'))
from geometry import normalized_weights, summarize_support, weighted_quantiles
from metrics import chemical_masks
from projection_fixed import smooth_progress, uniform_nodes
from projection_native import project_path
from reaction_distance_stats import DISTANCES, extract_row, sha256

LOG = logging.getLogger(__name__)
KT = 0.00198720425864083 * 300


def write(name: str, data: object) -> None:
    """Save strict authoritative JSON."""
    (HERE / name).write_text(json.dumps(data, indent=2, allow_nan=False) + '\n')


def summary(x: np.ndarray, weights: np.ndarray) -> dict:
    """Describe weighted distributions without an independence claim."""
    return dict(mean=float(np.average(x, weights=weights)),
                p10_median_p90=weighted_quantiles(x, weights))


def main() -> None:
    """Verify native identities and report unchanged-coordinate support/chemistry."""
    frozen = HERE.parent
    sources = json.loads((frozen / 'sources.json').read_text())
    cached = np.load(frozen / 'weights.npz')
    q, counts = cached['q'], cached['counts']
    weights = normalized_weights(cached['logweights'])
    proofs = defaultdict(list)
    for proof in sources['proofs']:
        proofs[proof['state_id']].append(proof)
    columns = (*DISTANCES, 'hg1_owner', 'nalpha_h1_owner', 'nalpha_h2_owner')
    values = {k: [] for k in columns}
    chronology, selected_q, hashes = [], [], {}
    for i, state in enumerate(sources['states']):
        native = []
        for proof in proofs[state['state_id']]:
            name = next(k for k in proof['source_sha256'] if k.endswith('.csv'))
            path = Path(name)
            hashes[name] = sha256(path)
            if hashes[name] != proof['source_sha256'][name]:
                raise ValueError(f'Native source changed: {path}')
            with path.open(newline='') as stream:
                native.extend(csv.DictReader(stream))
        selected = state['window_statistics']['selected_indices']
        if len(selected) != counts[i]:
            raise ValueError('Selected native count mismatch')
        for j in selected:
            raw = native[j]
            row = extract_row(raw)
            for key in columns:
                values[key].append(row[key])
            chronology.append((j + 1) * 0.05)
            selected_q.append([float(raw[k]) for k in ('q_acyl_A','q_act_A','q_del_A')])
        LOG.info('Exact native rows: %s (%d)', state['state_id'], len(selected))
    np.testing.assert_array_equal(np.array(selected_q), q)
    a = {k: np.array(v) for k, v in values.items()}
    history = np.repeat(np.arange(len(counts)), counts)
    time = np.array(chronology)
    path = np.array(sources['config']['path_3cv_A'])
    nodes, path_length = uniform_nodes(path, 153)
    parts = [smooth_progress(q[j:j+2000], nodes, 56.36835607868901)
             for j in range(0, len(q), 2000)]
    s = np.concatenate([p[0] for p in parts])
    gradient = np.concatenate([p[1] for p in parts])
    norm = np.linalg.norm(gradient, axis=1)
    hard = project_path(q, path)['s']
    masks = chemical_masks(a)
    labels = [x['state_id'] for x in sources['states']]
    edges = np.asarray(sources['config']['s_bin_edges'])
    mass = np.histogram(s, edges, weights=weights)[0]
    pmf = -KT * np.log(mass / mass[0])
    rows = []
    for b, (low, high) in enumerate(zip(edges[:-1], edges[1:], strict=True)):
        mask = (s >= low) & (s < high)
        if not mask.any():
            continue
        w = weights[mask]
        local = dict(lower=float(low), upper=float(high), center=float((low+high)/2),
                     pmf_kcal_mol=float(pmf[b]),
                     **summarize_support(mask, weights, history, labels))
        local['q_A'] = {k: summary(q[mask,j],w)
                        for j,k in enumerate(('acyl','activation','delivery'))}
        local['distances_A'] = {k: summary(a[k][mask], w) for k in DISTANCES}
        local['chemical_state_fractions'] = {k: float(w[v[mask]].sum()/w.sum())
                                             for k,v in masks.items()}
        local['HG1_owner_fractions'] = {str(k): float(w[a['hg1_owner'][mask] == k].sum()/w.sum())
                                       for k in np.unique(a['hg1_owner'][mask])}
        local['gradient_norm_per_A'] = summary(norm[mask],w)
        local['gradient_mean_components_per_A'] = np.average(gradient[mask],axis=0,weights=w).tolist()
        local['normalized_gradient_mean_direction'] = np.average(
            gradient[mask]/np.maximum(norm[mask,None],1e-300),axis=0,weights=w).tolist()
        local['production_time_ps'] = summary(time[mask],w)
        local['hard_coordinate'] = summary(hard[mask],w)
        local['global_hard_outside_fraction'] = float(w[((hard[mask]<0)|(hard[mask]>1))].sum()/w.sum())
        rows.append(local)
    endpoint = {}
    for name, mask in masks.items():
        w = weights[mask]
        endpoint[name] = dict(**summarize_support(mask,weights,history,labels),
                              bgp=summary(s[mask],w),hard=summary(hard[mask],w),
                              gradient_norm_per_A=summary(norm[mask],w),
                              hard_below_zero_fraction=float(w[hard[mask]<0].sum()/w.sum()),
                              hard_above_one_fraction=float(w[hard[mask]>1].sum()/w.sum()),
                              bgp_first_bin_fraction=float(w[s[mask]<edges[1]].sum()/w.sum()),
                              bgp_last_bin_fraction=float(w[s[mask]>=edges[-2]].sum()/w.sum()))
    # Finite differences check the analytic map; this does not alter lambda/nodes.
    check = np.linspace(0,len(q)-1,301,dtype=int)
    epsilon = 1e-6
    fd = []
    for j in range(3):
        dq=np.zeros(3);dq[j]=epsilon
        fd.append((smooth_progress(q[check]+dq,nodes,56.36835607868901)[0]-
                   smooth_progress(q[check]-dq,nodes,56.36835607868901)[0])/(2*epsilon))
    error = float(np.max(np.abs(np.column_stack(fd)-gradient[check])))
    if error > 1e-7:
        raise ValueError('Analytic gradient failed finite difference')
    np.savez_compressed(HERE/'frames.npz',q=q,weights=weights,s=s,gradient=gradient,
                        gradient_norm=norm,hard=hard,history=history,time_ps=time,**a,**masks)
    write('native_source_hashes.json',hashes)
    write('results.json',dict(frames=len(q),histories=len(counts),
          coordinate=dict(nodes=153,lambda_per_A2=56.36835607868901,path_length_A=path_length,
          gradient_space='q=(rCN-rCO,rOH-rNHalpha,rNHalpha-rNHsub), not Cartesian mass metric'),
          full_global_hard_below_zero_mass=float(weights[hard<0].sum()),
          full_global_hard_above_one_mass=float(weights[hard>1].sum()),
          bins=rows,chemical_ensembles=endpoint,
          weight_ESS_is_not_temporal_ESS=True,weights_refitted=False,
          source_files={str(frozen/k):sha256(frozen/k) for k in ('sources.json','weights.npz','point.json')},
          gradient_finite_difference_max_error=error))
    write('acceptance.json',dict(process_complete=True,exact_native_q_parity=True,
          native_source_hashes_verified=True,frames=len(q),gradient_max_error=error,
          scientific_scope='diagnostic only; neither equilibrated populations nor a validated kinetic barrier',
          sampling_converged=False))
    LOG.info('Diagnostic complete, %d exact native frames',len(q))


if __name__ == '__main__':
    logging.basicConfig(level=logging.INFO)
    main()
