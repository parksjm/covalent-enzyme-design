from pathlib import Path
import json,shutil,hashlib,subprocess,shlex,importlib.util,os
b=Path('/data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K');w=b/'analysis/expanded_movie_20261130_evening';p=w/'publication_pending'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
# Retain exact executed source before subsequent metadata-only revision.
f=w/'finalize.py';t=f.read_text();t=t.replace('        opening_mode="illustrative_bound_native_opening",\n        source_observations_preserved=True,\n        source_prefix_signature=json.loads((WORK / "frozen_checkpoint_acceptance.json").read_text())["source_prefix_signature"],\n','').replace('    shutil.copy2(WORK / "frozen_checkpoint_acceptance.json", bundle / "frozen_checkpoint_acceptance.json")\n','');(w/'executed_finalize.py').write_text(t)
shutil.copy2(w/'frozen_checkpoint_acceptance.json',p/'frozen_checkpoint_acceptance.json');m=json.loads((p/'manifest.json').read_text());m.update(opening_mode='illustrative_bound_native_opening',source_observations_preserved=True,source_prefix_signature=json.loads((w/'frozen_checkpoint_acceptance.json').read_text())['source_prefix_signature'],source_prefix_snapshot='frozen_checkpoint_acceptance.json');m['file_sha256']['frozen_checkpoint_acceptance.json']=sha(p/'frozen_checkpoint_acceptance.json');(p/'manifest.json').write_text(json.dumps(m,indent=2)+'\n');(p/'SHA256SUMS.txt').write_text(''.join(f'{sha(f)}  {f.name}\n' for f in sorted(p.iterdir()) if f.is_file() and f.name!='SHA256SUMS.txt'))
subprocess.run(['sha256sum','-c','SHA256SUMS.txt'],cwd=p,check=True)
text=Path('scripts/pull_nyl12_inspection.sh').read_text();section=text.split('# Current N-terminal relay publications:',1)[1];rules=shlex.split(section.split('rsync "${relay_current_rsync_args[@]}"',1)[1].split('"$remote:$movie_source/"',1)[0].replace('\\\n',''));args=shlex.split(text.split('relay_current_rsync_args=(',1)[1].split(')',1)[0]);dest=w/'actual_uncapped_pull';dest.mkdir();subprocess.run(['rsync',*args,*rules,str(p)+'/',str(dest)+'/'],check=True,stdout=(w/'actual_pull.log').open('w'));subprocess.run(['sha256sum','-c','SHA256SUMS.txt'],cwd=dest,check=True)
spec=importlib.util.spec_from_file_location('checks',w/'movie_checks.py');mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod);mod.full_tcl(dest,w/'test_neb_us_movie_loading.py',w/'pulled_viewer_fixture.log',m['atoms'],m['frames'])
# Portable pulled scene and all checksums pass before pointer publication.
name='verified_expanded178_representative120_20261130_evening';target=b/'vmd_progress'/name
if target.exists():raise ValueError('Immutable publication exists')
p.rename(target)
for pointer in ['current','latest_verified']:
 temporary=b/'vmd_progress'/('.expanded178_'+pointer);temporary.symlink_to(name);os.replace(temporary,b/'vmd_progress'/pointer)
result=dict(accepted=True,bundle=str(target),histories=178,source_observations=155200,frames=120,actual_DCD_frame0=m['first_frame_geometry'],native_VMD_rendered=False,strict_complete_Tcl=True,actual_filtered_pull_checksums=True,no_US_job_changes=True,prior_bundle_preserved=True)
(w/'publication_acceptance.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
