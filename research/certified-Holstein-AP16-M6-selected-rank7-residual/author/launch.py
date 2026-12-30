import subprocess,os,time,resource,json,hashlib
from pathlib import Path
sources=[('PARENT.sha256',Path(os.environ.get('AP16_PARENT_DIR','/tmp/ap16_center_m5'))),('CONTROL.sha256',Path(os.environ.get('AP16_CONTROL_DIR','/tmp/ap16_m5_residual'))),('JACOBI.sha256',Path(os.environ.get('AP16_JACOBI_DIR','/tmp/ap16_m5_jacobi')))]
for manifest,src in sources:
 for line in open(manifest):
  h,name=line.split();assert hashlib.file_digest(open(src/name,'rb'),'sha256').hexdigest()==h
cpus=sorted(os.sched_getaffinity(0))[:2];os.sched_setaffinity(0,set(cpus));t=time.monotonic()
subprocess.run(['python3','prepare_parent.py'],check=True,timeout=30)
with open('run.log','w') as f:subprocess.run(['./selected','exact'],stdout=f,stderr=subprocess.STDOUT,check=True,timeout=1720)
with open('score.log','w') as f:subprocess.run(['python3','score.py'],stdout=f,stderr=subprocess.STDOUT,check=True,timeout=max(1,1770-(time.monotonic()-t)))
r=resource.getrusage(resource.RUSAGE_CHILDREN)
o={'seconds':time.monotonic()-t,'conservativePriorSeconds':30,'cumulativeConservativeSeconds':30+time.monotonic()-t,'maxRssKiB':r.ru_maxrss,'cpus':cpus,'user':r.ru_utime,'system':r.ru_stime};assert r.ru_maxrss<=3.5*1024*1024
open('resources.json','w').write(json.dumps(o,indent=2)+'\n')
