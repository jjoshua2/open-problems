import subprocess, os,time,resource,json,hashlib
from pathlib import Path
parents={'q4.json':Path(os.environ.get('AP16_Q4_DIR','/tmp/ap16_center_m4')),'bank5.json':Path(os.environ.get('AP16_AQ5_DIR','/tmp/ap16_m4_residual')),'optimization.json':Path(os.environ.get('AP16_AQ5_DIR','/tmp/ap16_m4_residual'))}
for line in open('SOURCES.sha256'):
 h,name=line.split();assert hashlib.file_digest(open(parents[name]/name,'rb'),'sha256').hexdigest()==h
cpus=sorted(os.sched_getaffinity(0))[:2];os.sched_setaffinity(0,set(cpus));t=time.monotonic()
with open('propose.log','w') as f: subprocess.run(['./trial','propose'],stdout=f,stderr=subprocess.STDOUT,check=True,timeout=1700)
with open('exact.log','w') as f: subprocess.run(['./trial','exact'],stdout=f,stderr=subprocess.STDOUT,check=True,timeout=max(1,1800-(time.monotonic()-t)))
r=resource.getrusage(resource.RUSAGE_CHILDREN)
o={'seconds':time.monotonic()-t,'maxRssKiB':r.ru_maxrss,'cpus':cpus,'user':r.ru_utime,'system':r.ru_stime};assert r.ru_maxrss<=3.5*1024*1024
open('resources.json','w').write(json.dumps(o,indent=2)+'\n')
