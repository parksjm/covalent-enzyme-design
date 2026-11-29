#!/usr/bin/env bash
set -euo pipefail
cd /home/jpc/projects/covalent-enzyme-design-joint-20261129/qmmm/pa6_flipped_model30/13_deacylation_pilot/water_qm_preparation_20261129/baseline_relaxation_bsd_a100_20261129_attempt01
export AMBERHOME=/home/jpc/code/ambertools26_joint_20261129/venv LD_LIBRARY_PATH=/home/jpc/code/ambertools26_joint_20261129/venv/lib CUDA_VISIBLE_DEVICES='' OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONPATH=/home/jpc/projects/covalent-enzyme-design-joint-20261129/src
python3 - <<'PY'
from pathlib import Path
import hashlib,json,subprocess,shutil
c=json.loads(Path('command_manifest.json').read_text())
for n,h in {**c['input_sha256'],**c['runtime_sha256']}.items():
 if hashlib.sha256(Path(n).read_bytes()).hexdigest()!=h:raise ValueError('Input/runtime hash mismatch: '+n)
if shutil.disk_usage('.').free<16106127360:raise RuntimeError('Belowexisting15GiBdiskreserve')
s=subprocess.check_output(['ps','-eLo','user,lwp,psr,pcpu,comm'],text=True);Path('resource_before.txt').write_text(s)
for line in s.splitlines()[1:]:
 f=line.split()
 if f[0]!='root' and int(f[2]) in [10,138] and float(f[3])>10:raise RuntimeError('CPU10/sibling138occupied:'+line)
PY
ldd "$AMBERHOME/bin/sander" > runtime_ldd.txt
if grep -q 'not found' runtime_ldd.txt; then exit 90; fi
date -u +%FT%TZ > probe_started_utc.txt
timeout --signal=TERM --kill-after=10s 300s nice -n 15 taskset -c 10 "$AMBERHOME/bin/sander" -O -i probe.mdin -p system.prmtop -c model_frozen_source.ncrst -o probe.mdout -r probe.ncrst -inf probe.mdinfo > probe_engine.log 2>&1
date -u +%FT%TZ > probe_ended_utc.txt
nice -n 15 taskset -c 10 /home/jpc/projects/covalent-enzyme-design-joint-20261129/.venv/bin/python probecheck.py > probecheck.log 2>&1
date -u +%FT%TZ > started_utc.txt
set +e
timeout --signal=TERM --kill-after=10s 900s nice -n 15 taskset -c 10 "$AMBERHOME/bin/sander" -O -i minimize.mdin -p system.prmtop -c model_frozen_source.ncrst -o minimize.mdout -r minimize.ncrst -inf minimize.mdinfo > engine.log 2>&1
TASK_STATUS=$?
set -e
printf '%s\n' "$TASK_STATUS" > exit_code.txt
date -u +%FT%TZ > ended_utc.txt
nice -n 15 taskset -c 10 /home/jpc/projects/covalent-enzyme-design-joint-20261129/.venv/bin/python postcheck.py > postcheck.log 2>&1
exit "$TASK_STATUS"
