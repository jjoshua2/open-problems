"""A bounded transfer sweep; no skipping failed basis directions. Primary and
directed interval evaluations use identical rational kernel grid."""
import os,subprocess,concurrent.futures as cf
from pathlib import Path
cases=[('cc-pvdz.dat',30,'1.6','1/2'),('cc-pvdz.dat',30,'2.4','2/5'),('cc-pvdz.dat',30,'3.6','1/3'),('cc-pvdz.dat',50,'1.6','1/2'),('cc-pvdz.dat',50,'2.4','2/5'),('cc-pvdz.dat',50,'3.6','1/3'),('cc-pvtz.dat',50,'1.8','1/2'),('cc-pvtz.dat',30,'2.8','1/3')]
def run(spec):
 name,N,R,lam=spec;env={**os.environ,'OPENBLAS_NUM_THREADS':'1'}
 for alt in [False,True]:
  path=f'rowwise_{name}_{N}_{R}'+('_alt' if alt else '')+'.json'
  if Path(path).exists():continue
  with open(path.replace('.json','.log'),'w') as f:
   r=subprocess.run(['python','rowwise_chain.py',name,str(N),R,'0',lam],env={**env,'ALT':'1' if alt else '0'},stdout=f,stderr=subprocess.STDOUT)
  print(spec,alt,r.returncode,flush=True)
 return spec
if __name__=='__main__':
 with cf.ThreadPoolExecutor(max_workers=3) as ex:
  for r in ex.map(run,cases):print('done',r,flush=True)
