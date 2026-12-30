import subprocess,os,time,resource,json
from pathlib import Path
cpus=sorted(os.sched_getaffinity(0))[:2];os.sched_setaffinity(0,set(cpus));env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
t=time.monotonic();peak=0
with open('preflight.log','w') as f:
 p=subprocess.Popen(['python3','preflight.py'],stdout=f,stderr=subprocess.STDOUT,env=env)
 while p.poll() is None:
  try:peak=max(peak,int(next(x for x in open(f'/proc/{p.pid}/status') if x.startswith('VmRSS:')).split()[1]))
  except (FileNotFoundError,StopIteration):pass
  if peak>3.5*1024*1024 or time.monotonic()-t>1800:
   p.kill();p.wait();raise RuntimeError('resource cap')
  time.sleep(.05)
 assert p.returncode==0
r=resource.getrusage(resource.RUSAGE_CHILDREN)
o={'seconds':time.monotonic()-t,'maxRssKiB':r.ru_maxrss,'cpus':cpus,'user':r.ru_utime,'system':r.ru_stime}
assert r.ru_maxrss<=3.5*1024*1024
Path('resources-preflight.json').write_text(json.dumps(o,indent=2)+'\n');print(o)
