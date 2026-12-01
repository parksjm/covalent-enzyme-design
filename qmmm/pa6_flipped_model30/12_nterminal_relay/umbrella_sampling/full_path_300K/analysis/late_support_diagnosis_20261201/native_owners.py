"""Extract uncensored accepted native proton ownership and pair histograms."""
from __future__ import annotations
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path
import sys
import numpy as np


def main() -> None:
    """Report native source-bound last-two-production-block distributions."""
    requests=json.loads(Path(sys.argv[1]).read_text())
    report={}
    for request in requests:
        path=Path(request['prepared']); cfg=json.loads(path.read_text())
        specs=[s for s in cfg['windows'][0]['stages'] if s['pmf_included']]
        blocks=[]
        for spec in specs:
            stage=Path(spec['input']).parent
            receipt=stage/'analysis_acceptance.json'
            if not receipt.exists():
                raise FileNotFoundError(receipt)
            with (stage/'raw_features.csv').open() as stream:
                block=list(csv.DictReader(stream))
            if len(block)!=spec['steps']//100:
                raise ValueError('Incomplete native block')
            blocks.extend(block)
        rows=blocks[100:]
        q=np.array([[float(r[k]) for k in ('q_acyl_A','q_act_A','q_del_A')] for r in rows])
        if len(rows)!=request['count'] or hashlib.sha256(q.tobytes()).hexdigest()!=request['q_sha256']:
            raise ValueError('Native retained q differs from exact final192 pool')
        owners={k:dict(Counter(r[k] for r in rows)) for k in ('hg1_owner','nalpha_h1_owner','nalpha_h2_owner')}
        transitions={k:dict(Counter(f'{a[k]}->{b[k]}' for a,b in zip(rows,rows[1:]) if a[k]!=b[k])) for k in owners}
        inventory=Counter()
        for r in rows:
            inventory.update([json.dumps({k:v['owner'] for k,v in json.loads(r['hydrogen_owners']).items()},sort_keys=True)])
        report[request['id']]={'frames':len(rows),'owners':owners,'transitions':transitions,'proton_inventory':dict(inventory),'q':q.tolist(),'prepared_sha256':hashlib.sha256(path.read_bytes()).hexdigest()}
    json.dump(report,sys.stdout)


if __name__=='__main__':
    main()
