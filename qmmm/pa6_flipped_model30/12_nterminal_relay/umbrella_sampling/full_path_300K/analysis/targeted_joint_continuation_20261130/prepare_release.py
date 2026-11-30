"""Prepare the bounded November 30 relay continuation release."""
from pathlib import Path
import hashlib
import json
import shutil
import subprocess

ROOT = Path('/data/jpc/covalent-enzyme-design')
BASE = ROOT / 'qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K'
OUT = BASE / 'analysis/targeted_joint_continuation_20261130'

def digest(path: Path) -> str:
    """Return a file SHA-256 digest."""
    return hashlib.sha256(path.read_bytes()).hexdigest()

def main() -> None:
    """Collect explicit immutable endpoint inputs and qualified sources."""
    source = BASE / 'analysis/three_cv_pipeline_qualification_20261129/deployment/source_snapshot/src'
    shutil.copytree(source, OUT / 'source/src', ignore=shutil.ignore_patterns('__pycache__'))
    shutil.copy2(__file__, OUT / 'prepare_release.py')
    config = json.loads((BASE/'analysis/sharp03_resolution_20261129/checkpoint_release_attempt02/config.json').read_text())
    records = []
    for dep in config['deployments']:
        cfgpath = Path(dep['local_prepared'])
        cfg = json.loads(cfgpath.read_text())
        for label in dep['labels']:
            activation = label.startswith('activation_') and label.split('_')[1] in ('04','05','06','07') and len(cfg['windows']) == 28
            late = label.startswith('late_center')
            if not (activation or late):
                continue
            row = next(r for r in cfg['windows'] if r['label'] == label)
            parentstage = Path(dep['destination_base']) / Path(row['stages'][-1]['input']).parent
            receipt = json.loads((parentstage/'acceptance.json').read_text())
            if receipt['accepted'] is not True or receipt['every_integration_step_SCC_converged'] is not True:
                raise ValueError('Unaccepted source')
            folder = OUT/'assets'/label
            folder.mkdir(parents=True)
            remote = str(Path(dep['remote_prepared']).parent/Path(row['stages'][-1]['input']).parent/'restart.ncrst')
            command = ['scp',*dep['ssh_args'],f"{dep['host']}:{remote}",str(folder/'restart.ncrst')]
            result = subprocess.run(command,capture_output=True,text=True)
            with (OUT/'transport.jsonl').open('a') as handle:
                handle.write(json.dumps(dict(command=command,returncode=result.returncode,stderr=result.stderr))+'\n')
            result.check_returncode()
            if digest(folder/'restart.ncrst') != receipt['checkpoint_sha256']:
                raise ValueError('Returned endpoint differs from accepted checkpoint')
            for name in ['acceptance.json','process.json','run.mdin','umbrella.RST','analysis_outcome.json']:
                shutil.copy2(parentstage/name,folder/name)
            records.append(dict(label=label,parent_prepared=str(cfgpath),parent_sha256=digest(cfgpath),parent_row=row,parent_native_base=dep['destination_base'],source_host=dep['host'],source_restart_remote=remote,asset_restart=str(folder/'restart.ncrst'),checkpoint_sha256=receipt['checkpoint_sha256']))
    if len(records) != 12:
        raise ValueError(f'Expected12continuations,got{len(records)}')
    (OUT/'parent_records.json').write_text(json.dumps(records,indent=2)+'\n')
    shutil.copy2(BASE/'inputs/system.prmtop',OUT/'system.prmtop')
    shutil.copy2(BASE/'inputs/source_dimer.mdin',OUT/'source_dimer.mdin')
    (OUT/'source_manifest.json').write_text(json.dumps({str(p.relative_to(OUT)):digest(p) for p in OUT.rglob('*') if p.is_file()},indent=2)+'\n')

if __name__ == '__main__':
    main()
