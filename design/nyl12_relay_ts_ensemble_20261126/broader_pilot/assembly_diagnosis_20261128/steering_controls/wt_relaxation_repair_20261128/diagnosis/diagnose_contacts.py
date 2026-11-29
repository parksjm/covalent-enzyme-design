"""Read-only contact diagnosis of preserved WT Amber systems."""
import hashlib
import json
from pathlib import Path

import numpy as np
import parmed as pmd
from scipy.spatial import cKDTree

BASE = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent


def label(atom: pmd.Atom) -> dict:
    """Return an unambiguous topology atom label."""
    return dict(atom=atom.idx + 1, name=atom.name, residue=atom.residue.idx + 1,
                resname=atom.residue.name, element=atom.atomic_number,
                atom_type=atom.type)


def diagnose(seed: str) -> dict:
    """Compare original coordinates to the preserved minimization endpoint."""
    root = BASE / 'phase2/results' / f'WT_seed_{seed}/amber/relaxation'
    top = root / 'system/complex.prmtop'
    model = pmd.load_file(str(top))
    mol = np.zeros(len(model.atoms), dtype=int)
    cursor = 0
    for mi, count in enumerate(model.parm_data['ATOMS_PER_MOLECULE']):
        mol[cursor:cursor+count] = mi
        cursor += count
    exclusions = set()
    offset = 0
    for i, n in enumerate(model.parm_data['NUMBER_EXCLUDED_ATOMS']):
        for j in model.parm_data['EXCLUDED_ATOMS_LIST'][offset:offset+n]:
            if j:
                exclusions.add((min(i,j-1),max(i,j-1)))
        offset += n
    onefour = {}
    for d in model.dihedrals:
        if not d.improper and not d.ignore_end:
            pair = tuple(sorted((d.atom1.idx,d.atom4.idx)))
            onefour[pair] = dict(scee=d.type.scee, scnb=d.type.scnb)
    result = dict(natoms=len(model.atoms), n_onefour=len(onefour), coordinates={})
    files = [top]
    for name, path in [('initial',root/'system/complex.rst7'),
                       ('endpoint',root/'minimization/min.rst7')]:
        files.append(path)
        xyz = np.asarray(pmd.load_file(str(path)).coordinates).reshape(-1, 3)
        pairs = cKDTree(xyz).query_pairs(1.8, output_type='ndarray')
        delta = xyz[pairs[:,0]] - xyz[pairs[:,1]]
        dist = np.linalg.norm(delta,axis=1)
        groups = {}
        for ix in np.argsort(dist):
            i,j = map(int,pairs[ix])
            pair = (i,j)
            category = '1-4' if pair in onefour else ('excluded' if pair in exclusions else ('intramolecular_nonbond' if mol[i]==mol[j] else 'intermolecular_nonbond'))
            heavy = model.atoms[i].atomic_number > 1 and model.atoms[j].atomic_number > 1
            for key in [category,category+'_heavy' if heavy else category+'_with_H']:
                group = groups.setdefault(key,dict(count_below_1p8=0,closest=[]))
                group['count_below_1p8'] += 1
                if len(group['closest']) < 6:
                    entry = dict(distance=float(dist[ix]),a=label(model.atoms[i]),b=label(model.atoms[j]))
                    if pair in onefour:
                        entry.update(onefour[pair])
                    group['closest'].append(entry)
        bonds = sorted([(float(np.linalg.norm(xyz[b.atom1.idx]-xyz[b.atom2.idx])), b) for b in model.bonds], key=lambda x: x[0], reverse=True)
        longest_bonds = [dict(distance=d,a=label(b.atom1),b=label(b.atom2)) for d,b in bonds[:20]]
        # Explicit all 1-4 distances, independent of the 1.8 A cutoff.
        pf = np.array(list(onefour))
        df = np.linalg.norm(xyz[pf[:,0]]-xyz[pf[:,1]],axis=1)
        near14=[]
        for k in np.argsort(df)[:10]:
            i,j=map(int,pf[k]); near14.append(dict(distance=float(df[k]),a=label(model.atoms[i]),b=label(model.atoms[j]),**onefour[(i,j)]))
        target = model.atoms[17244]
        near = np.argsort(np.linalg.norm(xyz-xyz[target.idx],axis=1))[1:12]
        result['coordinates'][name] = dict(longest_bonds=longest_bonds,contacts=groups,closest_onefour=near14,target=label(target),target_neighbors=[dict(distance=float(np.linalg.norm(xyz[k]-xyz[target.idx])),**label(model.atoms[k])) for k in near])
    result['scaling_values'] = dict(scee=sorted(set(model.parm_data.get('SCEE_SCALE_FACTOR',[]))),scnb=sorted(set(model.parm_data.get('SCNB_SCALE_FACTOR',[]))))
    result['provenance']={str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in files}
    return result


def main() -> None:
    """Write compact authoritative contact evidence for both WT seeds."""
    result = {seed: diagnose(seed) for seed in ['2026112802','2026112801']}
    (OUT/'contact_diagnosis.json').write_text(json.dumps(result,indent=2)+'\n')
    for seed, value in result.items():
        for state, data in value['coordinates'].items():
            print(seed,state,{key: (entry['count_below_1p8'],entry['closest'][0]['distance']) for key,entry in data['contacts'].items()})
            print('closest14',data['closest_onefour'][0])


if __name__ == '__main__':
    main()
