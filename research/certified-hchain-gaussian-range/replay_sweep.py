import glob,json,os,subprocess,concurrent.futures as cf
from pathlib import Path
def replay(f):
 rows=json.load(open(f)); b=max(rows,key=lambda b:b['lower']) if rows else {'lambda_attraction':'1/2'}
 name,N,R=f.removesuffix('.json').removeprefix('extended_').split('_')
 if Path(f.replace('.json','_alt.json')).exists():return f,'exists'
 with open(f.replace('.json','_alt.log'),'w') as log:
  return f,subprocess.run(['python','extended_chain.py',name,N,R,'0',b['lambda_attraction']],stdout=log,stderr=subprocess.STDOUT,env={**os.environ,'OPENBLAS_NUM_THREADS':'1','ALT':'1'}).returncode
if __name__=='__main__':
 files=[f for f in glob.glob('extended_*.json') if not f.endswith('_alt.json')]
 with cf.ThreadPoolExecutor(max_workers=2) as ex:
  for r in ex.map(replay,files): print(r,flush=True)
