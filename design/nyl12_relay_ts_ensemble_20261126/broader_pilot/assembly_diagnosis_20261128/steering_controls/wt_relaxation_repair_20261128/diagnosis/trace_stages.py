"""Trace native and canonical backbone lengths without modifying inputs."""
import hashlib
import json
from pathlib import Path

import gemmi
import numpy as np

BASE = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent


def summarize(path: Path) -> dict:
    """Measure all present backbone bond lengths in a structure."""
    structure = gemmi.read_structure(str(path))
    bonds = []
    for chain in structure[0]:
        previous = None
        for residue in chain:
            atoms = {a.name: a for a in residue}
            if not {'N', 'CA', 'C', 'O'}.issubset(atoms):
                previous = None
                continue
            pairs = [('N', 'CA'), ('CA', 'C'), ('C', 'O')]
            for a, b in pairs:
                d = atoms[a].pos.dist(atoms[b].pos)
                bonds.append(dict(chain=chain.name,residue=str(residue.seqid),resname=residue.name,a=a,b=b,distance=d))
            if previous is not None:
                pr, pa = previous
                bonds.append(dict(chain=chain.name,residue=str(pr.seqid),next_residue=str(residue.seqid),resname=pr.name,a='C',b='N',distance=pa['C'].pos.dist(atoms['N'].pos)))
            previous = residue, atoms
    values = np.array([b['distance'] for b in bonds])
    return dict(sha256=hashlib.sha256(path.read_bytes()).hexdigest(), n_bonds=len(bonds),n_above_2=int(sum(values > 2)),n_below_1=int(sum(values < 1)),longest=sorted(bonds,key=lambda b:b['distance'],reverse=True)[:15],shortest=sorted(bonds,key=lambda b:b['distance'])[:8])


def main() -> None:
    """Preserve stage-wise evidence for both seeds."""
    report = {}
    for seed in ['2026112802','2026112801']:
        root = BASE/'phase2/results'/f'WT_seed_{seed}/amber'
        report[seed] = {name: summarize(root/name) for name in ['original_native_prediction.cif','canonical_pair_input.cif','canonical/roundtrip_mature_local.pdb','relaxation/system/complex_heavy_modular.pdb']}
        for name, data in report[seed].items():
            print(seed,name,data['n_above_2'],data['n_below_1'],data['longest'][0])
    (OUT/'stage_geometry.json').write_text(json.dumps(report,indent=2)+'\n')


if __name__ == '__main__':
    main()
