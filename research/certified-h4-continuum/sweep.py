import json,os,subprocess,concurrent.futures as cf
from pathlib import Path
rows=json.load(open('metadata.json'));cases=[(r['rx'],r['ry']) for r in rows]
def run(spec):
 rx,ry=spec
 for prog,prefix in [('rectangular.py','rect'),('alternate.py','alt_rect')]:
  f=f'{prefix}_{rx}_{ry}.json'
  if Path(f).exists():continue
  with open(f.replace('.json','.log'),'w') as log:
   r=subprocess.run(['python',prog,rx,ry],stdout=log,stderr=subprocess.STDOUT,env={**os.environ,'OPENBLAS_NUM_THREADS':'1'})
  print(spec,prog,r.returncode,flush=True)
 return spec
with cf.ThreadPoolExecutor(max_workers=2) as ex:
 for r in ex.map(run,cases):print('done',r,flush=True)
