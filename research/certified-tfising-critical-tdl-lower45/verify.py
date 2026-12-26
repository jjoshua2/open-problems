import numpy as np
from pathlib import Path
from itertools import product
from collections import Counter
from fractions import Fraction as F
import struct,base64,zlib,hashlib,json
# NumPy operations only exact signed int64, explicit universal L1 overflow guard before transforms/row products.
w=json.loads(Path('witness.json').read_text());R,C,Q=w['R'],w['C'],w['Q'];N=R*C;M=1<<N
assert (R,C)==(4,5)and Q>0
P=list(product(range(R),range(C)));idx={p:i for i,p in enumerate(P)}
raw=Path('official.json').read_bytes();assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()=='6f0f8a5aefd1d48ae2565491f455cd3354c4127a'
o=json.loads(raw);assert o['instance_id']=='TFIsing/square_inf_3.04438'and o['boundary']=='TDL'and F(str(o['params']['h']))==F(152219,50000)
trans=Counter(); Z=w['Z'];X=w['X']
assert len(X)==N and max(X)<=0 and sum(X)==-Q*F(152219,50000)
assert len({k for k,c in Z})==len(Z)
for mask,c in Z:
 assert 0<mask<M and mask.bit_count() in (2,4)
 sites=[P[i]for i in range(N)if mask>>i&1];x=min(p[0]for p in sites);y=min(p[1]for p in sites)
 trans[tuple((i-x,j-y)for i,j in sites)]+=c
assert {k:c for k,c in trans.items()if c}=={((0,0),(0,1)):-Q,((0,0),(1,0)):-Q}
a=zlib.decompress(base64.b64decode(''.join(Path(f).read_text().strip()for f in w['v_parts']),validate=True))
assert hashlib.sha256(a).hexdigest()==w['v_raw_SHA256']and len(a)==w['n_orbits']*4
v=np.frombuffer(a,dtype='<u4').astype(np.int64);assert min(v)==w['v_min']>0 and max(v)==w['v_max']
L1=sum(abs(c)for m,c in Z)+sum(abs(c)for c in X);assert L1*int(v.max())<2**63
S=np.arange(M,dtype=np.int64);leader=S.copy()
for a,b in product([0,1],repeat=2):
 t=sum(((S>>i)&1)<<idx[(R-1-x if a else x,C-1-y if b else y)]for i,(x,y) in enumerate(P))
 leader=np.minimum(leader,np.minimum(t,t^(M-1)))
reps,inv=np.unique(leader,return_inverse=True);assert len(reps)==len(v)
v=v[inv];diag=np.zeros(M,dtype=np.int64)
for m,c in Z:diag[m]=c
# Exact Walsh transform; absolute sum bound at every intermediate.
for k in range(N):
 D=diag.reshape(-1,2*(1<<k));u=D[:,:1<<k].copy();t=D[:,1<<k:].copy();D[:,:1<<k]=u+t;D[:,1<<k:]=u-t
av=diag*v
for i,c in enumerate(X):av+=c*v[S^(1<<i)]
# Per-state exact integer quotient; use arbitrary precision for product.
B=10**6
Cmin=min(int(a)*B//int(b)for a,b in zip(av,v));low=F(Cmin,Q*B)
assert all(B*int(a)>=Cmin*int(b)for a,b in zip(av,v))
print('source, translated oriented shape cancellations, positive vector, overflow guard, all',M,'literal Collatz rows PASS')
print('Q',Q,'L1',L1,'maxvec',w['v_max'],'C',Cmin,'lower',low,float(low),'gain',float(low-F(-256065790471,78643200000)))
assert low>F(-256065790471,78643200000)
j={'lower_exact':str(low),'lower_outward_10dp':str(F((low*10**10).__floor__(),10**10)),'Cmin':Cmin,'Q':Q,'B':B,'all_rows':M,'prior_exact':'-256065790471/78643200000'}
p=Path('result.json');j0=json.dumps(j,indent=2)+'\n'
if p.exists():assert p.read_text()==j0
else:p.write_text(j0)
