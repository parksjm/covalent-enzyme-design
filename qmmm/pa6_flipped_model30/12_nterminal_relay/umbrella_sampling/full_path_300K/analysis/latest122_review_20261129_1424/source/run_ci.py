"""Run qualified conditional block bootstrap for exactly the frozen full122 pool."""
from __future__ import annotations

import json
import logging
import time
from pathlib import Path

import numpy as np
from nyl12_covalent.relay_pooled_estimator import KT, make_projections, paired_bootstrap
from nyl12_covalent.relay_pooled_analysis import write
from nyl12_covalent.relay_umbrella_cv import RelayBiasWindow, cross_bias_energies

WORK = Path(__file__).resolve().parent.parent


def main() -> None:
    """Wait for the exact point fit then refit200 independent5ps block draws."""
    deadline = time.monotonic() + 72 * 3600
    while True:
        status = json.loads((WORK/'job/status.json').read_text())
        if status['exit_status'] is not None:
            if status['exit_status'] != 0:
                raise RuntimeError('Point job failed; no CI substitution')
            break
        if time.monotonic() > deadline:
            raise TimeoutError('Point acceptance wait expired')
        time.sleep(20)
    data = np.load(WORK/'dataset.npz')
    metadata = json.loads((WORK/'sources.json').read_text())
    fit = json.loads((WORK/'point.json').read_text())
    if not fit['connected']:
        raise ValueError('Disconnected point graph')
    q, counts = data['q'], data['counts']
    if np.any(counts < 200) or np.any(counts % 100):
        raise ValueError('Two retained5ps blocks required for every history')
    definitions = make_projections(q, metadata['config'])
    reduced = cross_bias_energies(dict(zip(('q_acyl', 'q_act', 'q_del'), q.T, strict=True)),[RelayBiasWindow(**s['bias']) for s in metadata['states']])/KT
    intervals = paired_bootstrap(reduced, counts, definitions, chunk=100, replicates=200, workers=2, initial_f_k=np.asarray(fit['f_k']))
    write(WORK/'bootstrap_100frames.json',intervals)
    write(WORK/'uncertainty_acceptance.json',dict(process_complete=True,replicates=200,block_ps=5,workers=2,minimum_blocks=int(counts.min()//100),scope='Conditional pointwise95%; not simultaneous or sampling convergence proof',sampling_converged=False))
    from matplotlib import pyplot as plt
    edges = definitions['hard']['edges']
    centers = (edges[:-1] + edges[1:]) / 2
    fig, ax = plt.subplots(figsize=(10, 6), constrained_layout=True)
    ax.plot(centers, fit['projections']['hard']['pmf'], color='#274b8b')
    ax.fill_between(centers, np.asarray(intervals['hard']['lower_95'], float), np.asarray(intervals['hard']['upper_95'], float), alpha=.2, color='#274b8b')
    ax.set(xlabel='Hard progress s', ylabel='ΔF (kcal mol⁻¹)', title='All122 histories; conditional pointwise95% CI\n200 global MBAR refits; 5ps blocks; sampling convergence unresolved')
    for ext in ('png', 'pdf'):
        fig.savefig(WORK / f'relay_pmf_all_supplemental_conditional_ci_20261129.{ext}', dpi=180)
    plt.close(fig)
    logging.info('Completed exact122 conditional200draw5ps bootstrap')


if __name__ == '__main__':
    logging.basicConfig(level=logging.INFO)
    main()
