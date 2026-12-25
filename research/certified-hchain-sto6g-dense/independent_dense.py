import json,os,math
import long_exact as m,altkernel
m.phi=altkernel.phi;m.expneg=altkernel.expneg
rows=sorted([json.loads(x) for x in open('metadata_dense.jsonl')],key=lambda r:(r['n'],-r['params']['R']))
out=[]
for r in rows:
 n=r['n'];R=str(r['params']['R']);rf=float(R);p=f'alt_dense_{n}_{R}.json'
 if os.path.exists(p):v=json.load(open(p))
 else:
  v=m.run(n,R,BW=min(n-1,math.ceil(15*2.8/rf)),L=math.ceil(9*2.8/rf),cut=math.ceil(10*2.8/rf));json.dump(v,open(p,'w'),indent=2)
 out.append(dict(id=r['id'],sha=r['sha'],**v));json.dump(out,open('independent_dense_results.json','w'),indent=2)
