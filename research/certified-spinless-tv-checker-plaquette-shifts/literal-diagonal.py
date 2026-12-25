import json,sys,itertools as it
import numpy as np
from collections import Counter
from fractions import Fraction as F
d=json.load(sys.stdin);base=d['base']
st=np.arange(1<<16,dtype=np.int64);z=np.array([2*((st>>i)&1)-1 for i in range(16)])
nn=sum(z[i]*z[j]for i,j in it.combinations(range(16),2)if abs(i%4-j%4)+abs(i//4-j//4)==1)
P=np.zeros(len(st),dtype=np.int64)
for y,x in it.product(range(3),repeat=2):
 i=x+4*y;j=i+1;k=i+4;l=i+5
 P+=(z[i]==-z[j])&(z[i]==-z[k])&(z[i]==z[l])
def co(w):return Counter({(k,tuple(h),tuple(z)):v for k,h,z,v in w['coeff']})
for w in d['shifted']:
 c=co(w);B=co(base);q=w['q'];assert q%base['q']==0
 for k,v in B.items():c[k]-=v*(q//base['q'])
 dd=np.zeros(len(st),np.int64);V=F(w['V']);W=F(w['W'])
 for (k,h,r),v in c.items():
  if not v:continue
  assert k=='Z' and not h
  dd+=v*np.prod(z[list(r)],axis=0)
 # direct diagonal shift: delta V q Σ z_i z_j + 4q W * 4/3 Σ Pchecker − omitted local scalar 6q W.
 a=(V-4)*q;b=16*q*W/3;t=6*q*W;assert a.denominator==b.denominator==t.denominator==1
 assert np.array_equal(dd,int(a)*nn+int(b)*P-int(t))
 print('literal all65536 local configurations: diagonal V/W field shift equality',V,W,'PASS')
