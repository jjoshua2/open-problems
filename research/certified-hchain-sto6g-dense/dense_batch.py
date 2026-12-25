import json,os,math
from long_exact import run
rows=sorted([json.loads(x) for x in open('metadata_dense.jsonl')],key=lambda r:(r['n'], -r['params']['R']))
trials={str(x['R']):x for x in json.load(open('dense_trial.json'))}
out=[]
for r in rows:
 n=r['n'];R=str(r['params']['R']);rf=float(R)
 fp=f'dense_{n}_{R}.json'
 if os.path.exists(fp):v=json.load(open(fp))
 elif n==22 and R in trials:v=trials[R]
 else:
  L=math.ceil(8*2.8/rf);cut=math.ceil(9*2.8/rf);BW=min(n-1,math.ceil(14*2.8/rf))
  v=run(n,R,BW,L,cut);json.dump(v,open(fp,'w'),indent=2)
 out.append(dict(id=r['id'],sha=r['sha'],**v));json.dump(out,open('dense_results.json','w'),indent=2)
