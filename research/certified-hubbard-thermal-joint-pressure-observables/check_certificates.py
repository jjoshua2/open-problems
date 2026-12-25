# Verify stored exact primal/dual witnesses; no numerical optimizer invoked.
from pathlib import Path
s=Path('qmbl_hubbard_pressure_joint_audit/independent.py').read_text().split('out=[]\nfor row in author:')[0]
exec(s.replace('import numpy as np','').replace('from scipy.optimize import linprog',''))
certs=json.load(open(P/'lp_certificates.json'))
expected={(r['n'],r['U'],r['T'],kind):r[kind]for r in author for kind in ['baseline','old','new']}
assert len(certs)==len(expected)==84
seen=set();ncert=0
for q in certs:
 key=(q['n'],q['U'],q['T'],q['kind']);assert key not in seen and key in expected;seen.add(key)
 n,u,t,kind=F(key[0]),key[1],F(key[2]),key[3]
 A,B,H=constraints(n,u,t,kind)
 obj=[(F(1),F(0),F(0)),(F(0),F(1),F(0)),(F(0),F(0),F(1)),(F(u),F(0),F(1))]
 assert len(q['certificates'])==4
 for j,record in enumerate(q['certificates']):
  assert record['index']==j and record['recorded']==expected[key][2*j:2*j+2]
  for sign,which in [(1,'min'),(-1,'max_negative')]:
   c=tuple(sign*x for x in obj[j]);w=record[which];x=list(map(F,w['x']));y=list(map(F,w['dual']));ix=w['basis']
   assert len(x)==3 and len(y)==len(ix) and len(set(ix))==len(ix) and min(y)>=0
   assert all(dot(a,x)<=b for a,b in zip(A,B))
   assert tuple(-sum(y[k]*A[i][z]for k,i in enumerate(ix))for z in range(3))==c
   optimum=dot(c,x);assert optimum==-sum(y[k]*B[i]for k,i in enumerate(ix))==F(w['objective'])
   bound=F(record['recorded'][0 if sign==1 else 1])
   delta=sign*(sign*optimum-bound);assert 0<=delta<=F(1,10**6)
   ncert+=1
assert len(seen)==84 and ncert==672
print('PASS all 672 stored exact primal/dual certificates, independent of floating solver')
