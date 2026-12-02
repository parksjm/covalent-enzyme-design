"""Offline whole audit flow with explicit non-native evaluator stub."""
from pathlib import Path
import importlib.util,json,re,numpy as np,hashlib
p=Path(__file__).with_name('audit_gradient.py').resolve();s=importlib.util.spec_from_file_location('audit',p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);original=m.BASE;tmp=original/'offline_stub_preflight03';tmp.mkdir()
for name in ['prepared.json','system.prmtop','seed_OG.ncrst','seed_Nalpha.ncrst','old_twoCV.RST']:(tmp/name).symlink_to(original/name)
class Stub:
 def __init__(self,top,rst,active,text,engine,branch,scale):
  assert not top.is_absolute() and len(str(top))<256 and str(branch)=='.'
  assert re.findall(r'\bnmropt\s*=\s*(\d+)',text)==['1'] and text.count('DISANG=umbrella.RST')==1
  assert scale==m.PATH_FORCE_TO_GRADIENT_SCALE
  assert hashlib.sha256(engine.read_bytes()).hexdigest()==json.loads((original/'prepared.json').read_text())['engine_sha256']
 def __call__(self,xyz):
  k=float(re.findall(r'rk2=([\d.eE+-]+)',Path('umbrella.RST').read_text())[-1]);og,h,n=13915,13916,13904;l=xyz[og]-xyz[h];r=xyz[n]-xyz[h];dl=np.linalg.norm(l);dr=np.linalg.norm(r);q=dl-dr;g=np.zeros_like(xyz);g[og]=l/dl;g[n]=-r/dr;g[h]=-l/dl+r/dr;Path('eval_00001.mdout').write_text('stub only; no native calculation');return k*(q+.3)**2/m.HARTREE_TO_KCAL_PER_MOL,2*k*(q+.3)*g
m.BASE=tmp;m.NativeSanderEvaluator=Stub;m.audit_dftb_scc=lambda text:{'verified_scc_history':True};calls=[];m.subprocess.run=lambda argv,check:calls.append(argv);m.main();assert len(calls)==1 and calls[0][-1]=='canary'
(original/'offline_preflight_acceptance.json').write_text(json.dumps({'accepted':True,'native_dispatch':False,'scope':'Entireauditflowstub;actualimports/nmropt1/shortDISANG/relativepaths/seeds/enginehash/gradientunits','production_released':False},indent=2)+'\n')
