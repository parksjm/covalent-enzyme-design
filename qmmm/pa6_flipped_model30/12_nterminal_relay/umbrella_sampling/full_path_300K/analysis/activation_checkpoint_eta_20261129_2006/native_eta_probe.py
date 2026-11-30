"""Read bounded exact-native progress and recent rates for requested paired8."""
import datetime
import hashlib
import json
from pathlib import Path
import re
import sys

request = json.loads(sys.argv[1])
prep = Path(request['remote_prepared'])
raw = prep.read_bytes()
assert hashlib.sha256(raw).hexdigest() == request['remote_sha256']
cfg = json.loads(raw)
windows = {w['label']:w for w in cfg['windows']}
now = datetime.datetime.now(datetime.timezone.utc)
result = {'observed_utc':now.isoformat(),'host':request['host'], 'prepared_sha256':hashlib.sha256(raw).hexdigest(),'workers':[]}
for label in request['labels']:
    base = prep.parent / label
    w = windows[label]
    status = json.loads((base/'window_status.json').read_text())
    job = json.loads((base/'job/status.json').read_text())
    ent = {'label':label,'window_status':status,'job_exit':job.get('exit_status'),'job_ended':job.get('ended_utc')}
    if label in request['activation_labels']:
        ent['stages']=[]
        for s in w['stages']:
            stage = base/s['label']
            row = {'stage':s['label'],'steps':s['steps'],'pmf_included':s['pmf_included'],'kind':s['kind'],'sampling_role':s['sampling_role']}
            p = stage/'process.json'
            if p.exists():
                row['process']=json.loads(p.read_text())
                row['process'].pop('command',None);row['process'].pop('short_alias_sources',None)
            p = stage/'acceptance.json'
            if p.exists():
                acc=json.loads(p.read_text());row['accepted']=acc.get('accepted');row['completed_steps']=acc.get('completed_steps');row['every_SCC_converged']=acc.get('every_integration_step_SCC_converged')
            p = stage/'mdinfo'
            if p.exists() and not row.get('accepted'):
                text=p.read_text(errors='replace');n=re.findall(r'NSTEP\s*=\s*(\d+)',text)
                row['live_nstep']=int(n[-1]) if n else None;row['mdinfo_age_seconds']=now.timestamp()-p.stat().st_mtime;row['mdinfo_tail']=text[-1200:]
            ent['stages'].append(row)
    result['workers'].append(ent)
print(json.dumps(result))
