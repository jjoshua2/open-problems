import subprocess,os,time,resource,json,hashlib
from pathlib import Path
sources=[('PARENT.sha256',Path(os.environ.get('AP16_PARENT_DIR','/tmp/ap16_center_m5'))),('CONTROL.sha256',Path(os.environ.get('AP16_CONTROL_DIR','/tmp/ap16_m5_residual'))),('SPARSE.sha256',Path(os.environ.get('AP16_SPARSE_DIR','/tmp/ap16_m6_selected'))),('FULL5.sha256',Path(os.environ.get('AP16_FULL5_DIR','/tmp/ap16_full_rank5'))),('FULL7.sha256',Path(os.environ.get('AP16_FULL7_DIR','/tmp/ap16_full_rank7')))]
for manifest,src in sources:
 for line in open(manifest):
  h,name=line.split();assert hashlib.file_digest(open(src/name,'rb'),'sha256').hexdigest()==h
p=json.load(open('preflight.json'));prior=max(60,p['censusSeconds']+30);assert prior<300
cpus=sorted(os.sched_getaffinity(0))[:2];os.sched_setaffinity(0,set(cpus));t=time.monotonic()
subprocess.run(['python3','prepare_parent.py'],check=True,timeout=20)
with open('run.log','w') as f:subprocess.run(['./full6','exact'],stdout=f,stderr=subprocess.STDOUT,check=True,timeout=max(1,1800-prior-30-(time.monotonic()-t)))
with open('optimization.log','w') as f:subprocess.run(['python3','optimize.py'],stdout=f,stderr=subprocess.STDOUT,check=True,timeout=max(1,1800-prior-(time.monotonic()-t)))
r=resource.getrusage(resource.RUSAGE_CHILDREN)
o={'seconds':time.monotonic()-t,'conservativePreflightSeconds':prior,'cumulativeConservativeSeconds':prior+time.monotonic()-t,'maxRssKiB':r.ru_maxrss,'cpus':cpus,'user':r.ru_utime,'system':r.ru_stime};assert r.ru_maxrss<=3.5*1024*1024 and o['cumulativeConservativeSeconds']<=1800
open('resources.json','w').write(json.dumps(o,indent=2)+'\n')
