#!/usr/bin/env bash
export STATUS_PATH=/home/jpc/projects/covalent-enzyme-design-joint-20261129/qualification/runtime/qualification_job_attempt02/status.json
exec >>/home/jpc/projects/covalent-enzyme-design-joint-20261129/qualification/runtime/qualification_job_attempt02/job.log 2>&1
cd -- /home/jpc/projects/covalent-enzyme-design-joint-20261129/qualification/runtime || exit $?
export AMBERHOME=/home/jpc/code/ambertools26_joint_20261129/venv
export LD_LIBRARY_PATH=/home/jpc/code/ambertools26_joint_20261129/venv/lib
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export CUDA_VISIBLE_DEVICES=''
export PYTHONPATH=/home/jpc/projects/covalent-enzyme-design-joint-20261129/src
/home/jpc/projects/covalent-enzyme-design-joint-20261129/.venv/bin/python -c 'import datetime,json,os; p=os.environ['"'"'STATUS_PATH'"'"']; d=json.load(open(p)); d['"'"'started_utc'"'"']=datetime.datetime.now(datetime.timezone.utc).isoformat().replace('"'"'+00:00'"'"','"'"'Z'"'"'); json.dump(d,open(p,'"'"'w'"'"'),indent=2,sort_keys=True); open(p,'"'"'a'"'"').write('"'"'\n'"'"')' || exit $?
finish_job() { JOB_EXIT=$?; export JOB_EXIT; trap - EXIT HUP INT TERM; /home/jpc/projects/covalent-enzyme-design-joint-20261129/.venv/bin/python -c 'import datetime,json,os,tempfile; p=os.environ['"'"'STATUS_PATH'"'"']; d=json.load(open(p)); d['"'"'ended_utc'"'"']=datetime.datetime.now(datetime.timezone.utc).isoformat().replace('"'"'+00:00'"'"','"'"'Z'"'"'); d['"'"'exit_status'"'"']=int(os.environ['"'"'JOB_EXIT'"'"']); fd,tmp=tempfile.mkstemp(dir=os.path.dirname(p)); f=os.fdopen(fd,'"'"'w'"'"'); json.dump(d,f,indent=2,sort_keys=True); f.write('"'"'\n'"'"'); f.close(); os.replace(tmp,p)' || exit 125; exit "$JOB_EXIT"; }
trap finish_job EXIT
trap 'exit 129' HUP
trap 'exit 130' INT
trap 'exit 143' TERM
/usr/bin/taskset -c 2,3,4,5,6,7,8,9 /usr/bin/bash /home/jpc/projects/covalent-enzyme-design-joint-20261129/qualification/runtime/run_all_qualification_attempt02.sh
