import json,os,resource,signal,subprocess,time,pathlib,shutil
CAP=int(1.5*2**30);MIN=1<<30
def avail():return int(next(l.split()[1] for l in open('/proc/meminfo') if l.startswith('MemAvailable:')))*1024
def caps():
 resource.setrlimit(resource.RLIMIT_AS,(CAP,CAP));os.sched_setaffinity(0,{2,3})
def pgRSS(pgid):
 total=0
 for p in os.listdir('/proc'):
  if not p.isdigit():continue
  try:
   if os.getpgid(int(p))!=pgid:continue
   for l in open('/proc/'+p+'/status'):
    if l.startswith('VmRSS:'):total+=int(l.split()[1])*1024;break
  except (FileNotFoundError,ProcessLookupError,PermissionError):pass
 return total
a0=avail();assert shutil.disk_usage('.').free>=3*2**30 and a0>=CAP+MIN and {2,3}<=os.sched_getaffinity(0)
start=time.monotonic();deadline=start+900;peak=0;mina=a0;stop=None;phases=[]
os.environ.update(OMP_NUM_THREADS='2',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',DEADLINE_MONOTONIC=str(deadline))
for cmd,log in [(['python3','score.py','prepare'],'verify.log'),(['g++','-O3','-fopenmp','-std=c++17','trial.cpp','-o','trial','-lgmpxx','-lgmp'],'compile.log'),(['./trial'],'run.log'),(['python3','score.py','score'],'score.log')]:
 with open(log,'w') as f:
  p=subprocess.Popen(cmd,stdout=f,stderr=subprocess.STDOUT,preexec_fn=caps,start_new_session=True);ts=time.monotonic()
  while p.poll() is None:
   a=avail();mina=min(mina,a);rss=pgRSS(p.pid);peak=max(peak,rss)
   if a<MIN or peak>CAP or time.monotonic()>deadline:
    stop='availability' if a<MIN else ('rss' if peak>CAP else 'wall');os.killpg(p.pid,signal.SIGTERM);break
   time.sleep(.3)
  rc=p.wait();phases.append(dict(command=cmd,exit=rc,wall=time.monotonic()-ts))
 if rc or stop:break
json.dump(dict(initialAvailable=a0,minAvailable=mina,monitoredPeakGroupRSS=peak,childPeakRSSKiB=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,wallSeconds=time.monotonic()-start,cpus=[2,3],phases=phases,stop=stop),open('resources.json','w'),indent=2)
