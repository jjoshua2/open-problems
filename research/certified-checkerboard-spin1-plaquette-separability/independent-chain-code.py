
import numpy as np,json
from pathlib import Path
from itertools import combinations
from fractions import Fraction as F
p=Path("qmbl_checkerboard_s1_stateclass")
x=np.load(p/"chain12_q.npy");N=12
assert x.dtype==np.float64 and np.all(np.isfinite(x))and np.all(x>0)
# Independent balanced positive/negative sets, integer encoding in base3 little endian.
pow3=[3**i for i in range(N)];base=sum(pow3)
states={}
for k in range(N//2+1):
 for neg in combinations(range(N),k):
  free=sorted(set(range(N))-set(neg));mn=sum(pow3[i]for i in neg)
  for pos in combinations(free,k):
   s=base-mn+sum(pow3[i]for i in pos);states[s]=(neg,pos)
codes=sorted(states);lookup={s:i for i,s in enumerate(codes)};assert len(codes)==len(x)==73789
qF=[F(float(v))for v in x];den=max(v.denominator for v in qF);assert all(den%v.denominator==0 for v in qF)
q=[int(v*den)for v in qF];assert min(q)>0
best=None;nt=0
for i,s in enumerate(codes):
 neg,pos=states[s];m=[0]*N
 for j in neg:m[j]=-1
 for j in pos:m[j]=1
 y=sum(m[j]*m[j+1]for j in range(N-1))*q[i]
 for j in range(N-1):
  # spin1 ladder coefficient physical +1, Marshall sign −1. Explicit transfer.
  if m[j]<1 and m[j+1]>-1:y-=q[lookup[s+pow3[j]-pow3[j+1]]];nt+=1
  if m[j]>-1 and m[j+1]<1:y-=q[lookup[s-pow3[j]+pow3[j+1]]];nt+=1
 R=F(y,q[i]*11)
 best=R if best is None else min(best,R)
assert nt==761332
r=json.loads((p/"chain12.json").read_text());assert best==F(r["exact_row_min"])
L=F((best*10**9)//1,10**9);assert L==F(r["per_bond_lower"])
print("INDEPENDENT CHAIN exact",len(q),nt,min(q),best,L,flush=True)
