import os,json,pathlib,subprocess,time,collections,datetime
P=pathlib.Path

def sample():
 return {int(x.split()[0][3:]):list(map(int,x.split()[1:])) for x in P('/proc/stat').read_text().splitlines() if x.startswith('cpu') and x[3:4].isdigit()}
a=sample();time.sleep(2);b=sample();cpu=[]
for n,v in b.items():
 d=[x-y for x,y in zip(v,a[n])]; t=sum(d[:8]); idle=d[3]+d[4]
 base=P('/sys/devices/system/cpu')/f'cpu{n}'/'topology'
 cpu.append({'cpu':n,'socket':int((base/'physical_package_id').read_text()),'core':int((base/'core_id').read_text()),'busy_pct':round(100*(t-idle)/t,1) if t else None})
uid=os.getuid();procs=[]
for p in P('/proc').iterdir():
 if not p.name.isdigit():continue
 try:
  s=(p/'stat').read_text().rsplit(')',1)[1].split();u=p.stat().st_uid;comm=(p/'comm').read_text().strip()
  if u==uid or comm in ['sander','sander.MPI']:
   item={'pid':int(p.name),'uid':u,'comm':comm,'state':s[0],'cpu':int(s[36]),'threads':int(s[17])}
   if u==uid and comm in ['sander','sander.MPI','python','python3','pmemd.cuda_SPFP','pmemd.cuda']:
    item['cwd']=str((p/'cwd').resolve())
    item['affinity']=sorted(os.sched_getaffinity(int(p.name)))
   procs.append(item)
 except (PermissionError,FileNotFoundError,ProcessLookupError):continue
ps=subprocess.run(['ps','-eo','user=,comm=,pcpu=,nlwp='],text=True,capture_output=True)
users={}
for line in ps.stdout.splitlines():
 parts=line.split()
 if len(parts)!=4:continue
 user,comm,pcpu,nlwp=parts
 u=users.setdefault(user,{'cpu_pct':0.,'processes':0,'active_commands':{}});u['cpu_pct']+=float(pcpu);u['processes']+=1
 if float(pcpu)>=10:u['active_commands'][comm]=u['active_commands'].get(comm,0)+1
for u in users.values():u['cpu_pct']=round(u['cpu_pct'],1)
def run(args):
 r=subprocess.run(args,capture_output=True,text=True);return {'returncode':r.returncode,'stdout':r.stdout,'stderr':r.stderr}
print(json.dumps({'utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'host':os.uname().nodename,'load':os.getloadavg(),'physical_cores':len({(c['socket'],c['core']) for c in cpu}),'logical_cpus':len(cpu),'cpu_snapshot_seconds':2,'cpus':cpu,'user_cpu_aggregates':users,'own_processes':procs,'sessions':run(['who']),'tmux':run(['tmux','list-sessions','-F','#{session_name}']),'gpu':run(['nvidia-smi','--query-compute-apps=pid,process_name,used_memory','--format=csv,noheader']),'queued':{x:run([x,'-u',os.environ.get('USER','jpc')]) for x in ['squeue'] if __import__('shutil').which(x)}}))
