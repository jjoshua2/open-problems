import subprocess,os,time,resource,json
cpus=sorted(os.sched_getaffinity(0))[:2];os.sched_setaffinity(0,set(cpus));env=dict(os.environ,OMP_NUM_THREADS='2',OPENBLAS_NUM_THREADS='1')
start=time.monotonic();peak=0;prior=60 # conservative includes fixed DP/Q census/input/compile compute
with open('proof.log','w') as f:
 p=subprocess.Popen(['./pairproof'],stdout=f,stderr=subprocess.STDOUT,env=env)
 while p.poll() is None:
  try:peak=max(peak,int(next(x for x in open(f'/proc/{p.pid}/status') if x.startswith('VmRSS:')).split()[1]))
  except (FileNotFoundError,StopIteration,ProcessLookupError):pass
  if peak>3.5*1024*1024 or time.monotonic()-start+prior>1800:
   p.kill();p.wait();raise RuntimeError(f'cap failed RSS {peak}')
  time.sleep(.1)
 assert p.returncode==0,p.returncode
r=resource.getrusage(resource.RUSAGE_CHILDREN);o={'seconds':time.monotonic()-start,'conservativePriorSeconds':prior,'cumulativeSeconds':time.monotonic()-start+prior,'maxRssKiB':r.ru_maxrss,'cpus':cpus,'user':r.ru_utime,'system':r.ru_stime};assert r.ru_maxrss<=3.5*1024*1024
open('resources-proof.json','w').write(json.dumps(o,indent=2)+'\n');print(o)
