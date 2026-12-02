"""Release only the authorized two-history production after actual canary gates."""
from datetime import datetime, timezone
import json
import logging
import os
from pathlib import Path
import subprocess
import sys
import time
BASE=Path(__file__).resolve().parent


def main() -> None:
    """Wait finitely for exact native canaries, then run existing pinned controller."""
    logging.basicConfig(level=logging.INFO)
    lock=BASE/'production_follower_exclusive.lock'
    descriptor=os.open(lock,os.O_CREAT|os.O_EXCL|os.O_WRONLY,0o600)
    os.write(descriptor,str(os.getpid()).encode());os.close(descriptor)
    cfg=json.loads((BASE/'prepared.json').read_text())
    if len(cfg['windows'])!=2 or any(r['bias']['force_constants']!=[100,100,50] or r['bias']['centers_A'][2]!=-.3 for r in cfg['windows']):raise ValueError('Authorized twohistoryk50contract changed')
    text=(BASE/'pilot_diagnostics.py').read_text()
    if '50 * (values["q_act"] - target) ** 2' not in text or '10 * (values["q_act"] - target) ** 2' in text:raise ValueError('Nativecacheenergyreconstruction is not actualk50')
    while datetime.now(timezone.utc)<datetime.fromisoformat(cfg['deadline_utc']):
        state=json.loads((BASE/'audit_canary_job/status.json').read_text())
        if state['exit_status'] is not None:
            if state['exit_status']!=0:raise ValueError('Nativeaudit/canaryjob failed; productionforbidden')
            gate=json.loads((BASE/'native_export_cache_gate.json').read_text());gradient=json.loads((BASE/'native_bias_gradient_acceptance.json').read_text())
            if not (gate['accepted'] and gradient['accepted'] and gate['actual_native_histories']==2 and gate['frames']==20 and gate['bias_matrix_shape']==[65,20] and gate['all9_QM_H_inventory'] and gate['strict_frozen_legacy_exterior'] and gate['no_frames_censored']):raise ValueError('Actualnativecanarycontract failed')
            logging.info('Actualnativeenergygradient/canarygatespassed; releasing2historyproductionwithoutpooling')
            subprocess.run([sys.executable,str(BASE/'run_pilot.py'),'production'],check=True)
            return
        time.sleep(30)
    raise TimeoutError('Authorized12hdeadline reachedbeforeproductionrelease')


if __name__=='__main__':main()
