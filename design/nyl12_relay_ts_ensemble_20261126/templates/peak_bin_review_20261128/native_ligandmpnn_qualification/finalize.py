"""Combine independent native LigandMPNN qualification acceptance records."""
from __future__ import annotations

import json
import logging
from pathlib import Path

from qualify import NAMES, OUT, sha, write


def main() -> None:
    """Require all four scientific controls and independent successful jobs."""
    receipt_names = ['qualification.json', 'model_feature_controls.json',
                     'full_forward_acceptance.json']
    receipts = {name:json.loads((OUT/name).read_text()) for name in receipt_names}
    for record in receipts.values():
        assert record['accepted'] is True
        assert len(record['parents']) == 4
        assert [r['name'] for r in record['parents']] == NAMES
        assert all(r['accepted'] for r in record['parents'])
    for job in ['job_attempt01', 'model_job_attempt01', 'full_forward_job_attempt03']:
        assert json.loads((OUT/job/'status.json').read_text())['exit_status'] == 0
    for r in receipts['full_forward_acceptance.json']['parents']:
        assert sha(Path(r['output_path'])) == r['output_sha256']
    for record in receipts.values():
        for name,digest in record.get('source_hashes', record.get('hashes', {})).items():
            assert sha(Path(name)) == digest
    original = receipts['qualification.json']['source_hashes']
    for p in (OUT/'native_source_snapshot').glob('*.py'):
        expected = [h for name,h in original.items() if name.endswith('/'+p.name)]
        assert len(expected) == 1 and sha(p) == expected[0]
    plan = json.loads((OUT/'generation_plan.json').read_text())
    plan.update(native_input_qualification_complete=True, approved_for_launch=False,
        qualification_receipts={n:str(OUT/n) for n in receipt_names},
        qualification_scope='Full trained checkpoint forward of existing native sequence; no new sequences sampled',
        policy='Lead/PI decides any new generation after WT control review; current pool12 unchanged')
    write(OUT/'generation_plan_review_ready.json', plan)
    summary = dict(accepted=True, native_input_qualification_complete=True,
        parents=4, parser_featurize_pass=4, trained_feature_mask_control_pass=4,
        trained_native_sequence_full_forward_pass=4, ligand_context_influence_pass=4,
        current_pool12_unchanged=True, sampled_sequences=0,
        gpu_used=False, production_source_changes=False,
        remaining_before_generation=['Lead/PI decision after WT control review'],
        scientific_limits=['Coordinate/element context is not a bond-order/TS energetic model',
            'PES stationary point, committor and US/PMF convergence unverified',
            'Separate shoulder must not be labelled a verified TI1'],
        historical_failures=['full_forward_job_attempt01 missing symmetry caller key',
            'full_forward_job_attempt02 diagnostic NLL gather index dtype'],
        coverage='Operational scripts; pytest code coverage not measured',
        receipts={n:sha(OUT/n) for n in receipt_names})
    write(OUT/'readiness.json', summary)
    files = [p for p in OUT.rglob('*') if p.is_file() and '__pycache__' not in p.parts]
    write(OUT/'artifact_hashes.json', {str(p.relative_to(OUT)):sha(p) for p in sorted(files)})
    logging.info('Accepted4/4 parser,trainedvisibility,fullforward and ligand influence')


if __name__ == '__main__':
    logging.basicConfig(level=logging.INFO)
    main()
