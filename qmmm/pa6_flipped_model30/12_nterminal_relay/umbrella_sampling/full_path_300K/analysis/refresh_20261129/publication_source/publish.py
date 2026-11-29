"""Publish frozen full122 relay artifacts through the established plots pull."""
from __future__ import annotations

import hashlib
import json
import logging
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import time

WORK = Path(__file__).resolve().parent.parent
PLOTS = WORK.parent.parent / "plots"
ROOT = Path('/data/jpc/covalent-enzyme-design')


def digest(path: Path) -> str:
    """Return one file's SHA256 identity."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def journal(phase: str, action: str) -> None:
    """Append required publication action provenance, failing closed."""
    subprocess.run([
        sys.executable, str(ROOT/'scripts/record_agent_action.py'),
        '--log', str(ROOT/'output_agent_actions/20261021.jsonl'),
        '--agent', 'relay_pmf_refresh_publication', '--phase', phase,
        '--action', action, '--permission-mode', 'escalated',
        '--reason', 'Publish approved exact full122 relay point/conditional CI through existing plots pull',
        '--rollback', 'Preserve authoritative refresh originals and dated publication; no sampling changed',
    ], check=True, capture_output=True, text=True)


def atomic_write(target: Path, payload: bytes) -> None:
    """Atomically install a verified payload without replacing different content."""
    expected = hashlib.sha256(payload).hexdigest()
    if target.exists():
        if digest(target) != expected:
            raise ValueError(f'Dated publication already exists with different content: {target}')
        return
    handle, name = tempfile.mkstemp(prefix='.'+target.name+'.', suffix='.tmp', dir=target.parent)
    with os.fdopen(handle, 'wb') as stream:
        stream.write(payload)
        stream.flush()
        os.fsync(stream.fileno())
    temporary = Path(name)
    if digest(temporary) != expected:
        raise ValueError(f'Temporary publication hash mismatch: {temporary}')
    os.replace(temporary, target)
    if digest(target) != expected:
        raise ValueError(f'Published hash mismatch: {target}')


def publish(stem: str, conditional_ci: bool) -> None:
    """Publish both verified figures and a compact origin-bound summary."""
    journal('intent', f'Publish {stem} PNG/PDF and origin-bound summary JSON')
    figures = {ext: WORK/f'{stem}.{ext}' for ext in ('png', 'pdf')}
    origins = {str(p): digest(p) for p in figures.values()}
    summary_path = WORK/'summary.json'
    summary = json.loads(summary_path.read_text())
    metadata = {
        'figure_identity': stem, 'independent_histories': 122,
        'retained_frames': 135200,
        'maximum_kcal_mol': summary['maximum_kcal_mol'],
        'maximum_s': summary['maximum_s'], 'reference_s': summary['reference_s'],
        'support': summary['support'], 'groups': summary['groups'],
        'sampling_converged': False,
        'conditional_ci_current': conditional_ci,
        'uncertainty': 'Conditional pointwise95%,200 global MBAR refits,5ps blocks; not convergence proof' if conditional_ci else 'Pending for this exact frozen pool; point figure has no CI',
        'origin_sha256': dict(origins, **{str(p):digest(p) for p in [summary_path, WORK/'selection.json', WORK/'analysis_request.json', WORK/'sources.json']}),
        'ci_status': str(WORK/'ci_complete_package_job/status.json'),
        'protocol': summary['protocol'],
    }
    if conditional_ci:
        metadata['origin_sha256'][str(WORK/'bootstrap_100frames.json')] = digest(WORK/'bootstrap_100frames.json')
        metadata['origin_sha256'][str(WORK/'uncertainty_acceptance.json')] = digest(WORK/'uncertainty_acceptance.json')
    for ext, source in figures.items():
        atomic_write(PLOTS/f'{stem}.{ext}', source.read_bytes())
    atomic_write(PLOTS/f'{stem}.json', (json.dumps(metadata, indent=2)+'\n').encode())
    journal('outcome', f'Published and verified dated {stem} PNG/PDF/JSON; origin hashes {json.dumps(origins, sort_keys=True)}')
    logging.info('Published %s', stem)


def wait_ci() -> None:
    """Wait for the existing exact CI job and publish only a successful result."""
    journal('intent', 'Wait for existing exact122 CI retry; no duplicate fit launched')
    deadline = time.monotonic() + 72*3600
    while True:
        status = json.loads((WORK/'ci_complete_package_job/status.json').read_text())
        code = status['exit_status']
        if code is not None:
            if code != 0:
                raise RuntimeError(f'Exact122 CI retry failed exit{code}; inspect retained ci_complete_package_job/job.log')
            break
        if time.monotonic() > deadline:
            raise TimeoutError('Exact122 CI publication wait exceeded72h')
        time.sleep(30)
    accepted = json.loads((WORK/'uncertainty_acceptance.json').read_text())
    if accepted['replicates'] != 200 or accepted['block_ps'] != 5 or accepted['process_complete'] is not True:
        raise ValueError('Exact CI acceptance contract failed')
    publish('relay_pmf_all_supplemental_conditional_ci_20261129', True)
    journal('outcome', 'Existing exact122 CI succeeded and matching dated artifacts published to plots')


if __name__ == '__main__':
    logging.basicConfig(level=logging.INFO)
    try:
        if sys.argv[1] == 'point':
            publish('relay_pmf_all_supplemental_20261129', False)
        elif sys.argv[1] == 'wait-ci':
            wait_ci()
        else:
            raise ValueError('Expected point or wait-ci')
    except Exception as error:
        journal('outcome', f'Publication failed explicitly; originals retained: {error!r}')
        raise
