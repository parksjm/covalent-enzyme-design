#!/usr/bin/env bash
set -euo pipefail
cd /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/13_deacylation_pilot/water_qm_preparation_20261129/native_probe_geranium_20261129_attempt01
export AMBERHOME=/data/jpc/code/ambertools26/venv LD_LIBRARY_PATH=/data/jpc/code/ambertools26/venv/lib CUDA_VISIBLE_DEVICES='' OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 - <<'PY'
from pathlib import Path
import hashlib,json
c=json.loads(Path('command_manifest.json').read_text())
for n,h in {**c['input_sha256'],**c['runtime_sha256']}.items():
 if hashlib.sha256(Path(n).read_bytes()).hexdigest()!=h:raise ValueError('Input/runtime hash mismatch: '+n)
PY
ldd /data/jpc/code/ambertools26/venv/bin/sander > runtime_ldd.txt
if grep -q 'not found' runtime_ldd.txt; then exit 90; fi
ps -eo user,pid,psr,pcpu,stat,args > resource_before.txt
date -u +%FT%TZ > started_utc.txt
set +e
timeout --signal=TERM --kill-after=10s 300s nice -n 15 taskset -c 1 /data/jpc/code/ambertools26/venv/bin/sander -O -i probe.mdin -p system.prmtop -c model_frozen_source.ncrst -o probe.mdout -r probe.ncrst -inf probe.mdinfo > engine.log 2>&1
TASK_STATUS=$?
set -e
printf '%s\n' "$TASK_STATUS" > exit_code.txt
date -u +%FT%TZ > ended_utc.txt
exit "$TASK_STATUS"
