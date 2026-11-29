"""Freeze and fit the latest accepted relay pool with unchanged native MBAR."""
from __future__ import annotations

import json
import logging
from pathlib import Path

import numpy as np
from collect import collect, inventory
from nyl12_covalent.relay_pooled_sources import BASE, load_cohort
from nyl12_covalent.relay_pooled_estimator import point
from nyl12_covalent.relay_pooled_analysis import write
from nyl12_covalent.relay_umbrella_analysis_io import digest

WORK = Path(__file__).resolve().parent.parent


def freeze() -> None:
    """Freeze accepted prefixes and preserve authoritative native path mapping."""
    selected = inventory()
    assert all(x['eligible'] for x in selected['supplemental_lineages'])
    native = json.loads((WORK / 'native_inventory.json').read_text())
    extra = []
    boundary = BASE / 'activation_support_boundary_20261128/prepared.json'
    cfg = json.loads(boundary.read_text())
    for w in cfg['windows']:
        extra.append(dict(group='reactant_boundary6', prepared=str(boundary), native_root=str(boundary.parent), window=w['label'], horizon_ps=30))
    for c in native['cohorts']:
        for h in c['histories']:
            assert h['horizon_ps'] >= 10
            extra.append(dict(group=c['group'], prepared=str(WORK / 'native_sources' / c['group'] / 'prepared.json'), native_root=c['root'], **h))
    write(WORK / 'selection.json', dict(original=selected, additional=extra, native_inventory_sha256=digest(WORK / 'native_inventory.json'), discard_once_production_ps=5, estimator='unchanged global MBAR native two-CV umbrella bias', sampling_converged=False))


def run() -> None:
    """Validate native parity, fit one global MBAR and publish exact point data."""
    selection = json.loads((WORK / 'selection.json').read_text())
    old = collect(selection['original'], WORK)
    groups = [old]
    for h in selection['additional']:
        prepared = Path(h['prepared'])
        cfg = json.loads(prepared.read_text())
        cfg['windows'] = [w for w in cfg['windows'] if w['label'] == h['window']]
        adapter = WORK / 'source_adapters' / h['group'] / h['window']
        adapter.mkdir(parents=True)
        (adapter / h['window']).symlink_to(prepared.parent / h['window'], target_is_directory=True)
        manifest = adapter / 'prepared.json'
        write(manifest, cfg)
        result = load_cohort(manifest, h['horizon_ps'], old['config'], h['group'], 1)
        if result is None:
            raise ValueError('Frozen source disappeared')
        for proof in result['proofs']:
            proof['native_path'] = str(Path(h['native_root']) / h['window'] / Path(proof['path']).parent.name / 'analysis_acceptance.json')
        groups.append(result)
    states = [s for g in groups for s in g['states']]
    proofs = [p for g in groups for p in g['proofs']]
    assert len(states) == len({s['state_id'] for s in states}) == 122
    csvs = [next(v for k, v in p['source_sha256'].items() if k.endswith('.csv')) for p in proofs]
    assert len(csvs) == len(set(csvs))
    data = dict(q=np.concatenate([g['q'] for g in groups]), counts=np.concatenate([g['counts'] for g in groups]), states=states, proofs=proofs, config=old['config'], bootstrap_eligible=True, inventory=selection)
    write(WORK / 'sources.json', {k:v for k,v in data.items() if k not in ('q','counts')})
    np.savez_compressed(WORK / 'dataset.npz', q=data['q'], counts=data['counts'])
    write(WORK / 'analysis_request.json', dict(selection_sha256=digest(WORK/'selection.json'),dataset_sha256=digest(WORK/'dataset.npz'),sources_sha256=digest(WORK/'sources.json'), config=data['config'], uncertainty='Not yet computed for this frozen pool; no stale CI displayed'))
    logging.info('Frozen %s histories / %s retained frames',len(states),len(data['q']))
    report, definitions, _, weights = point(data)
    write(WORK / 'point.json', report)
    np.savez_compressed(WORK / 'weights.npz',q=data['q'],counts=data['counts'],logweights=weights,f_k=report['f_k'])
    from plot_refresh import publish
    publish(report, definitions, data)
    write(WORK/'acceptance.json',dict(process_complete=True,native_parity_validated=True,independent_histories=122,retained_frames=len(data['q']),connected=report['connected'],sampling_converged=False,conditional_ci_current=False))


if __name__ == '__main__':
    import sys
    logging.basicConfig(level=logging.INFO)
    if sys.argv[1] == 'freeze':
        freeze()
    elif sys.argv[1] == 'run':
        run()
    else:
        raise ValueError('Unknown action')
