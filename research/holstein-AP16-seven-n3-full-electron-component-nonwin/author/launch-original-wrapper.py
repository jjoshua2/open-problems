import subprocess,os,time,resource,json,hashlib
from pathlib import Path
assert hashlib.file_digest(open('/tmp/ap16_weighted_seven_pair/SHA256SUMS','rb'),'sha256').hexdigest()=='a9423ef5a184f36874507d1d898d3a47215dbd9743ccff220b5d6705c0bf1cda'
assert hashlib.file_digest(open('/tmp/ap16_weighted_seven_pair_peer/SHA256SUMS','rb'),'sha256').hexdigest()=='90ff885d6ac57f34fd38f974967b674696e9b0cb23b9ccbe17d4173c6bbfebbe'
p=Path('/tmp/ap16_weighted_seven_pair/proof-input.txt');lines=p.read_text().splitlines(keepends=True);header=lines[:24];i=24
for n in (1,2,3):
 h=lines[i].split();assert int(h[0])==n;ne=int(h[-1]);j=i+1+23*ne
 if n==3:assert Path('n3-input.txt').read_text()==''.join(header+lines[i:j])
 i=j
assert i==len(lines)
cpus=sorted(os.sched_getaffinity(0))[:2];os.sched_setaffinity(0,set(cpus));env=dict(os.environ,OMP_NUM_THREADS='2',OPENBLAS_NUM_THREADS='1')
start=time.monotonic();peak=0;prior=60
with open('proof.log','w') as f:
 p=subprocess.Popen(['./component','exact'],stdout=f,stderr=subprocess.STDOUT,env=env)
 while p.poll() is None:
  try:peak=max(peak,int(next(x for x in open(f'/proc/{p.pid}/status') if x.startswith('VmRSS:')).split()[1]))
  except (FileNotFoundError,StopIteration):pass
  if peak>3.5*1024*1024 or time.monotonic()-start+prior>1800:
   p.kill();p.wait();raise RuntimeError(f'cap failed RSS {peak}')
  time.sleep(.1)
 assert p.returncode==0,p.returncode
r=resource.getrusage(resource.RUSAGE_CHILDREN);o={'seconds':time.monotonic()-start,'conservativePriorSeconds':prior,'cumulativeSeconds':time.monotonic()-start+prior,'maxRssKiB':r.ru_maxrss,'cpus':cpus,'user':r.ru_utime,'system':r.ru_stime};assert r.ru_maxrss<=3.5*1024*1024
open('resources.json','w').write_text(json.dumps(o,indent=2)+'\n');print(o)
