import numpy as np,sys,json,hashlib,zlib,base64
from itertools import product
from collections import Counter
from fractions import Fraction as F
def check(w,result,parts):
 R,C,Q=w['R'],w['C'],w['Q'];assert (R,C,Q)==(4,5,120000000)
 N=R*C;M=1<<N;Z=w['Z'];X=w['X']
 assert len(X)==20 and all(type(x)==int and x<=0 for x in X) and sum(X)==-Q*F(152219,50000)
 assert len({m for m,c in Z})==len(Z)
 # independent all-translation symbolic literal support audit on L=7,8 tori.
 for L in [7,8]:
  total=Counter();field=Counter()
  for x,y in product(range(L),repeat=2):
   for i,c in enumerate(X):a,b=divmod(i,C);field[((x+a)%L,(y+b)%L)]+=c
   for m,c in Z:
    assert 0<m<M and m.bit_count()in [2,4]
    support=tuple(sorted((((x+i//C)%L)*L+(y+i%C)%L)for i in range(N)if m>>i&1))
    assert len(set(support))==len(support)
    total[support]+=c
  want={tuple(sorted((x*L+y,((x+dx)%L)*L+(y+dy)%L))):-Q for x,y in product(range(L),repeat=2)for dx,dy in [(1,0),(0,1)]}
  assert len(want)==2*L*L and {k:v for k,v in total.items()if v}==want
  assert len(field)==L*L and set(field.values())=={-Q*F(152219,50000)}
  print("literal translated torus",L,"all support coefficients PASS",len(total),flush=True)
 # shape reduction by literal displacement from lexicographic anchor; independent from author's coordinate minima.
 shape=Counter()
 for m,c in Z:
  supp=[divmod(i,C)for i in range(N)if m>>i&1];a,b=supp[0]
  shape[tuple((i-a,j-b)for i,j in supp)]+=c
 assert {k:v for k,v in shape.items()if v}=={((0,0),(0,1)):-Q,((0,0),(1,0)):-Q}
 raw=zlib.decompress(base64.b64decode(''.join(p.strip()for p in parts),validate=True))
 assert hashlib.sha256(raw).hexdigest()==w['v_raw_SHA256']
 values=np.frombuffer(raw,dtype='<u4').astype(np.int64)
 assert len(values)==132096 and int(values.min())==w['v_min']>0 and int(values.max())==w['v_max']
 L1=sum(abs(c)for m,c in Z)+sum(abs(c)for c in X)
 assert L1*int(values.max())<2**63
 S=np.arange(M,dtype=np.uint32)
 # alternate exact row chunks. Reverse each 5bit row; reverse four row chunks; global xor.
 rev=np.array([int(f'{i:05b}'[::-1],2)for i in range(32)],dtype=np.uint32)
 chunks=[(S>>(5*i))&31 for i in range(4)]
 H=sum(rev[u]<<(5*i)for i,u in enumerate(chunks))
 V=sum(u<<(5*(3-i))for i,u in enumerate(chunks))
 HV=sum(rev[u]<<(5*(3-i))for i,u in enumerate(chunks))
 leaders=np.minimum.reduce([S,H,V,HV,S^(M-1),H^(M-1),V^(M-1),HV^(M-1)])
 reps=np.flatnonzero(leaders==S)
 assert len(reps)==len(values)
 v=values[np.searchsorted(reps,leaders)]
 assert np.array_equal(reps[np.searchsorted(reps,leaders)],leaders)
 # Direct evaluate every diagonal by parity(popcount), not Walsh transform.
 diagonal=np.zeros(M,np.int64)
 for m,c in Z:
  diagonal+=c*(1-2*(np.bitwise_count(S&np.uint32(m))&1).astype(np.int64))
 av=v*diagonal
 for i,c in enumerate(X):av+=c*v[S^(1<<i)]
 B=1000000;Cmin=min(B*int(x)//int(y)for x,y in zip(av,v))
 assert Cmin==result['Cmin']
 assert min(B*int(x)-Cmin*int(y)for x,y in zip(av,v))>=0
 low=F(Cmin,B*Q);assert low==F(result['lower_exact'])>F(result['prior_exact'])
 assert F((low*10**10).__floor__(),10**10)==F(result['lower_outward_10dp'])
 print('all exact literal rows',M,'orbits',len(reps),'Cmin',Cmin,'L1',L1,'floor',low,'PASS',flush=True)
if __name__=='__main__':
 w=json.load(open(sys.argv[1]));result=json.load(open(sys.argv[2]));parts=[open(x).read()for x in sys.argv[3:]]
 check(w,result,parts)
