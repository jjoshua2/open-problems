import os,subprocess,time,resource,json,hashlib,sys
from pathlib import Path
root=Path(__file__).resolve().parent; p=root/'qmbl_holstein_adaptive'; audit=root/'qmbl_holstein_adaptive_independent_audit'
assert hashlib.file_digest(open(root/'original.tar.gz','rb'),'sha256').hexdigest()=='42486f2825cae1a38f1984d2d12b2e7eb9705b6851b45c3f35458a8feb2a3d0e'
assert hashlib.file_digest(open(root/'independent.tar.gz','rb'),'sha256').hexdigest()=='0125f8ebe56b11fa95acd75af443f9d5a544efdd604b020b14fb76afb485f449'
cpus=sorted(os.sched_getaffinity(0))[:2];os.sched_setaffinity(0,set(cpus))
env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1')
start=time.monotonic();runinfo=[]
def step(name,args,cwd):
 t=time.monotonic();peak=0
 with open(root/(name+'.log'),'w') as f:
  proc=subprocess.Popen(args,cwd=cwd,env=env,stdout=f,stderr=subprocess.STDOUT)
  while proc.poll() is None:
   try:
    line=next(x for x in open(f'/proc/{proc.pid}/status') if x.startswith('VmRSS:'))
    peak=max(peak,int(line.split()[1]))
   except (FileNotFoundError,StopIteration,ProcessLookupError):pass
   if peak>2*1024*1024 or time.monotonic()-start>600:
    proc.kill();proc.wait();raise RuntimeError(f'cap failed {name} RSS{peak}')
   time.sleep(.05)
  assert proc.returncode==0,(name,proc.returncode)
 runinfo.append({'step':name,'seconds':time.monotonic()-t,'peakRssKiB':peak})
 print(name,runinfo[-1],flush=True)
step('original-manifest',['sha256sum','-c','SHA256SUMS'],p)
step('independent-manifest',['sha256sum','-c','SHA256SUMS'],audit)
w=[f'piece_n{i}_witness.json' for i in (1,2,3)]
step('fixed-sector-primary',[sys.executable,'verify_piece.py',*w],p)
step('fixed-sector-qside',[sys.executable,'independent.py',*w],p)
step('archived-transfer-cover',[sys.executable,'transfer_cover.py'],p)
step('external-independent-audit',[sys.executable,str(audit/'check.py'),str(p)],audit)
step('finite-ap16-transfer',[sys.executable,'finite_transfer.py'],root)
r=resource.getrusage(resource.RUSAGE_CHILDREN)
out={'seconds':time.monotonic()-start,'maxRssKiB':r.ru_maxrss,'cpus':cpus,'steps':runinfo,'user':r.ru_utime,'system':r.ru_stime}
assert r.ru_maxrss<=2*1024*1024 and out['seconds']<=600
(root/'resources.json').write_text(json.dumps(out,indent=2)+'\n')
