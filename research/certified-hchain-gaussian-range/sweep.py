import concurrent.futures as cf,os,subprocess
from pathlib import Path
rs=['1','1.2','1.4','1.6','2','2.4','2.8','3.2','3.6']
def run(r):
 f=f'dz_sweep_{r}.log'
 with open(f,'w') as w:
  return r,subprocess.run(['python','extended_chain.py','cc-pvdz.dat','10',r,'0','1/3','2/5','1/2','3/5'],stdout=w,stderr=subprocess.STDOUT,env={**os.environ,'OPENBLAS_NUM_THREADS':'1'}).returncode
if __name__=='__main__':
 with cf.ThreadPoolExecutor(max_workers=2) as ex:
  for result in ex.map(run,rs): print(result,flush=True)
