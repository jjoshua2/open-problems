import subprocess,os,time,resource,json,hashlib
from pathlib import Path
parent=Path(os.environ.get("AP16_PARENT_DIR","/tmp/ap16_center_m5"));control=Path(os.environ.get("AP16_CONTROL_DIR","/tmp/ap16_m5_residual"))
for manifest,src in [('PARENT.sha256',parent),('CONTROL.sha256',control)]:
 for line in open(manifest):
  h,name=line.split();assert hashlib.file_digest(open(src/name,'rb'),'sha256').hexdigest()==h
cpus=sorted(os.sched_getaffinity(0))[:2];os.sched_setaffinity(0,set(cpus));t=time.monotonic()
with open('moments.log','w') as f:subprocess.run(['./moments','exact'],stdout=f,stderr=subprocess.STDOUT,check=True,timeout=1750)
with open('optimization.log','w') as f:subprocess.run(['python3','optimize.py'],stdout=f,stderr=subprocess.STDOUT,check=True,timeout=max(1,1800-(time.monotonic()-t)))
r=resource.getrusage(resource.RUSAGE_CHILDREN)
o={'seconds':time.monotonic()-t,'maxRssKiB':r.ru_maxrss,'cpus':cpus,'user':r.ru_utime,'system':r.ru_stime};assert r.ru_maxrss<=3.5*1024*1024
open('resources.json','w').write(json.dumps(o,indent=2)+'\n')
