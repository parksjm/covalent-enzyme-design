"""Audit native stronger-bias energies/gradients before isolated canaries."""
from pathlib import Path
import hashlib
import importlib.util
import json
import os
import re
import subprocess
import sys
import numpy as np
from parmed.amber import Rst7
BASE = Path(__file__).resolve().parent
PARITY = BASE.parents[1] / 'direct_native_parity_20261202/release01'
spec = importlib.util.spec_from_file_location('qualified_parity', PARITY / 'evaluate.py')
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)
from nyl12_covalent.native_sander_cli import NativeSanderEvaluator, PATH_FORCE_TO_GRADIENT_SCALE, HARTREE_TO_KCAL_PER_MOL
from nyl12_covalent.dftb_scc_validation import audit_dftb_scc
from nyl12_covalent.relay_umbrella_cv import FEATURES


def main() -> None:
    """Compare native k50−k10 against exact40(q_act+.3)^2 gradient."""
    cfg=json.loads((BASE/'prepared.json').read_text())
    active=np.zeros(104922,dtype=bool);active[cfg['active_ids_0based']]=True
    text=module.input_text('old')
    text, count = re.subn(r'\bnmropt\s*=\s*\d+', 'nmropt=1', text)
    assert count == 1
    text = re.sub(r'^\s*DISANG=.*$', '', text, flags=re.M) + "\n&wt TYPE='END' /\nDISANG=umbrella.RST\n"
    assert text.count('DISANG=') == 1
    head, sep, dlfind = text.partition('&dlfind')
    assert sep
    dlfind, nmr = dlfind.split("&wt TYPE='END' /", 1)
    text = head + "&wt TYPE='END' /" + nmr + '&dlfind' + dlfind

    results=[]
    for owner in ['OG','Nalpha']:
        rst=Rst7.open(str(BASE/f'seed_{owner}.ncrst'));xyz=np.asarray(rst.coordinates).reshape(-1,3)
        values=[];gradients=[]
        for k in [10,50]:
            folder=BASE/f'gradient_{owner}_k{k}';folder.mkdir()
            (folder/'system.prmtop').symlink_to(BASE/'system.prmtop')
            (folder/'umbrella.RST').write_text((BASE/'old_twoCV.RST').read_text()+FEATURES['q_act'].amber_restraint(-.3,k))
            initial=Path.cwd()
            try:
                os.chdir(folder)
                ev=NativeSanderEvaluator(Path('system.prmtop'),rst,active,text,Path('/data/jpc/code/ambertools26/venv/bin/sander'),Path('.'),PATH_FORCE_TO_GRADIENT_SCALE)
                energy,gradient=ev(xyz)
                assert audit_dftb_scc(Path('eval_00001.mdout').read_text())['verified_scc_history']
                np.savez_compressed('native_result.npz',energy_kcal_mol=energy*HARTREE_TO_KCAL_PER_MOL,gradient=gradient)
                values.append(energy*HARTREE_TO_KCAL_PER_MOL);gradients.append(gradient)
            finally:os.chdir(initial)
        og,h,n=13915,13916,13904
        left=xyz[og]-xyz[h];right=xyz[n]-xyz[h];dl=np.linalg.norm(left);dr=np.linalg.norm(right);q=dl-dr
        assert abs(q-FEATURES['q_act'].value(xyz,rst.box))<1e-9
        derivative=np.zeros_like(xyz);derivative[og]=left/dl;derivative[n]=-right/dr;derivative[h]=-left/dl+right/dr
        analytic=80*(q+.3)*derivative
        delta=gradients[1]-gradients[0];gerror=float(np.max(np.abs(delta[active]-analytic[active])));eerror=abs(values[1]-values[0]-40*(q+.3)**2)
        fd=[]
        for atom in [og,h,n]:
            for axis in range(3):
                x=xyz.copy();x[atom,axis]+=1e-5;plus=40*(FEATURES['q_act'].value(x,rst.box)+.3)**2;x[atom,axis]-=2e-5;minus=40*(FEATURES['q_act'].value(x,rst.box)+.3)**2;fd.append(abs((plus-minus)/2e-5-analytic[atom,axis]))
        record={'owner':owner,'q_act_A':q,'energy_difference_error_kcal_mol':eerror,'max_gradient_difference_error_kcal_mol_A':gerror,'finite_difference_max_error':max(fd),'native_settings':'exactlegacyDIRECT; only coefficient10to50','accepted':bool(eerror<=1e-4 and gerror<=1e-3 and max(fd)<=1e-4)}
        results.append(record)
        (BASE/f'gradient_{owner}_comparison.json').write_text(json.dumps(record,indent=2)+'\n')
        if not record['accepted']:raise ValueError(f'Native biasgradient gate failed: {record}')
    (BASE/'native_bias_gradient_acceptance.json').write_text(json.dumps({'accepted':True,'comparisons':results,'backend_source_manifest_sha256':hashlib.sha256((PARITY/'manifest.json').read_bytes()).hexdigest(),'prospective_energy_tolerance':1e-4,'prospective_gradient_tolerance':1e-3},indent=2)+'\n')
    subprocess.run([sys.executable,str(BASE/'run_pilot.py'),'canary'],check=True)


if __name__=='__main__':main()
