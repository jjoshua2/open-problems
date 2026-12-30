import subprocess,os,time,resource,json,hashlib
from pathlib import Path
sources=[('PARENT.sha256',Path(os.environ.get('AP16_PARENT_DIR','/tmp/ap16_center_m5'))),('CONTROL.sha256',Path(os.environ.get('AP16_CONTROL_DIR','/tmp/ap16_m5_residual'))),('SPARSE.sha256',Path(os.environ.get('AP16_SPARSE_DIR','/tmp/ap16_m6_selected')))]
for manifest,src in sources:
 for line in open(manifest):
  h,name=line.split();assert hashlib.file_digest(open(src/name,'rb'),'sha256').hexdigest()==h
cpus=sorted(os.sched_getaffinity(0))[:2];os.sched_setaffinity(0,set(cpus));t=time.monotonic()
subprocess.run(['python3','prepare_parent.py'],check=True,timeout=30)
with open('run.log','w') as f:subprocess.run(['./full','exact'],stdout=f,stderr=subprocess.STDOUT,check=True,timeout=1750)
with open('optimization.log','w') as f:subprocess.run(['python3','optimize.py'],stdout=f,stderr=subprocess.STDOUT,check=True,timeout=max(1,1800-(time.monotonic()-t)))
r=resource.getrusage(resource.RUSAGE_CHILDREN)
o={'seconds':time.monotonic()-t,'maxRssKiB':r.ru_maxrss,'cpus':cpus,'user':r.ru_utime,'system':r.ru_stime};assert r.ru_maxrss<=3.5*1024*1024
open('resources.json','w').write(json.dumps(o,indent=2)+'\n')
