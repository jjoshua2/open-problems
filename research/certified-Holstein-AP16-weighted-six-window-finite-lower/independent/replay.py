# Reproduction of fixed-witness replay; no optimization.
import subprocess,resource,time,os
from pathlib import Path
base=Path.cwd();p=base/'qmbl_holstein_adaptive';i=base/'qmbl_holstein_adaptive_independent_audit'
A=Path('/tmp/ap16_weighted_six_lower')
if not p.exists():subprocess.run(['tar','-xzf',str(A/'original.tar.gz')],check=True)
if not i.exists():subprocess.run(['tar','-xzf',str(A/'independent.tar.gz')],check=True)
if not (base/'original-certified.json').exists():(base/'original-certified.json').write_bytes((p/'certified.json').read_bytes())
t=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2147483648,2147483648))
env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1')
steps=[('original-manifest',['sha256sum','-c','SHA256SUMS'],p),('independent-manifest',['sha256sum','-c','SHA256SUMS'],i)]
w=[f'piece_n{k}_witness.json' for k in (1,2,3)]
steps.extend([('primary',['python','verify_piece.py',*w],p),('qside',['python','independent.py',*w],p),('cover',['python','transfer_cover.py'],p),('old-independent',['python',str(i/'check.py'),str(p)],i)])
for name,args,cwd in steps:
 st=time.monotonic()
 with open(name+'.log','w') as f:subprocess.run(args,cwd=cwd,env=env,stdout=f,stderr=subprocess.STDOUT,check=True,timeout=max(1,600-(time.monotonic()-t)))
 print(name,time.monotonic()-st,flush=True)
assert (p/'certified.json').read_bytes()==(base/'original-certified.json').read_bytes()
print('all archived witnesses passed byte-identical',time.monotonic()-t,resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)
