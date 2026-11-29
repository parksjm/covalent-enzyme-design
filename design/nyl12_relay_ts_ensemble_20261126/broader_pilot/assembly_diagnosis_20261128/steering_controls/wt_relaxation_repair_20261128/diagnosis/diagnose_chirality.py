"""Measure fixed-order geometric chirality, retaining native chain labels."""
import hashlib
import json
from pathlib import Path

import gemmi
import numpy as np

BASE = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent
REPO = next(p for p in OUT.parents if (p/'cif/n12c.cif').exists())
DEGENERATE_THRESHOLD = 0.2  # A^3; diagnostic near-planarity threshold, not a gate.


def triple(center: gemmi.Atom, first: gemmi.Atom, second: gemmi.Atom,
           third: gemmi.Atom) -> float:
    """Return signed triple product of three vectors from the fixed center."""
    origin = np.array(center.pos.tolist())
    vectors = [np.array(a.pos.tolist())-origin for a in (first, second, third)]
    return float(np.dot(vectors[0], np.cross(vectors[1], vectors[2])))


def measure(path: Path) -> dict:
    """Measure all available non-glycine CA and threonine CB centers."""
    centers = {'alpha': [], 'threonine_beta': []}
    for chain in gemmi.read_structure(str(path))[0]:
        for residue in chain:
            atoms = {a.name: a for a in residue if a.altloc in ('\x00', 'A')}
            metadata = dict(chain=chain.name,residue=str(residue.seqid),resname=residue.name)
            if residue.name != 'GLY' and {'N','CA','C','CB'} <= atoms.keys():
                centers['alpha'].append(dict(**metadata,volume=triple(atoms['CA'],atoms['N'],atoms['C'],atoms['CB'])))
            if residue.name == 'THR' and {'CA','CB','OG1','CG2'} <= atoms.keys():
                centers['threonine_beta'].append(dict(**metadata,volume=triple(atoms['CB'],atoms['CA'],atoms['OG1'],atoms['CG2'])))
    return dict(path=str(path),sha256=hashlib.sha256(path.read_bytes()).hexdigest(),centers=centers)


def main() -> None:
    """Write counts and explicit inverted-center identities for all stages."""
    inputs = {'crystal': REPO/'cif/n12c.cif'}
    for seed in ['2026112801','2026112802']:
        root = BASE/'phase2/results'/f'WT_seed_{seed}/amber'
        inputs[f'{seed}_native'] = root/'original_native_prediction.cif'
        inputs[f'{seed}_canonical_native'] = root/'canonical_pair_input.cif'
        inputs[f'{seed}_failed_or_converged_endpoint'] = root/'postprocess/canonical_before_after'/f'WT_seed_{seed}_after/canonical_mature_local.pdb'
    raw = {key: measure(path) for key,path in inputs.items()}
    signs = {}
    for center in ['alpha','threonine_beta']:
        values = [r['volume'] for r in raw['2026112801_native']['centers'][center]]
        signs[center] = 1 if sum(v>0 for v in values)>sum(v<0 for v in values) else -1
    result = dict(definition={'alpha':'dot(N-CA,cross(C-CA,CB-CA))','threonine_beta':'dot(CA-CB,cross(OG1-CB,CG2-CB))'}, units='angstrom^3',degenerate_abs_threshold=DEGENERATE_THRESHOLD,reference_signs=signs,structures={})
    for key, data in raw.items():
        summaries = {}
        for center, records in data.pop('centers').items():
            inverted = [r for r in records if r['volume']*signs[center]<-DEGENERATE_THRESHOLD]
            degenerate = [r for r in records if abs(r['volume'])<=DEGENERATE_THRESHOLD]
            summaries[center] = dict(n=len(records),reference_sign=signs[center],n_inverted=len(inverted),n_degenerate=len(degenerate),inverted=inverted,degenerate=degenerate,min_volume=min((r['volume'] for r in records),default=None),max_volume=max((r['volume'] for r in records),default=None))
        result['structures'][key] = dict(**data,summary=summaries)
        print(key,{c:(v['n'],v['n_inverted'],v['n_degenerate']) for c,v in summaries.items()})
    (OUT/'chirality_diagnosis.json').write_text(json.dumps(result,indent=2)+'\n')


if __name__ == '__main__':
    main()
