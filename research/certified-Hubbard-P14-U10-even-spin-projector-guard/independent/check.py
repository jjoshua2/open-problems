from pathlib import Path
from fractions import Fraction as F
import numpy as np,json,hashlib
P=Path('../hubbard_p14_u10_even_spin_projector_author')
masks=sorted(i for i in range(1<<14) if i.bit_count()==4);assert len(masks)==1001
q=np.fromfile(P/'q-full.i64',dtype='<i8').reshape(1001,1001)
x=np.fromfile(P/'X-full.i64',dtype='<i8').reshape(1001,1001)
orb=np.load(P/'physical-map.npy').reshape(1001,1001);q0=np.array(list(map(int,(P/'q.txt').read_text().splitlines())),dtype=np.int64)
assert np.array_equal(q,q0[orb])
old=np.loadtxt(P/'moments.tsv',dtype=np.int64);assert len(old)==71603 and np.array_equal(x,old[:,-1][orb])
result={}
for name,a in [('q',q),('X',x)]:
 s=np.argwhere(a!=a.T);i,j=map(int,s[0]);result[name]=dict(mismatch_ordered=len(s),mismatch_unordered=len(s)//2,first_index=i*1001+j,swapped_index=j*1001+i,masks=[masks[i],masks[j]],rank=[i,j],values=[int(a[i,j]),int(a[j,i])],max_abs_difference=int(np.max(abs(a-a.T))))
 r=i*1001+j;assert i!=j
result['lambda_symmetry']=dict(mismatch_ordered=sum(int(x[i,j])*int(q[j,i])!=int(x[j,i])*int(q[i,j]) for i in range(1001) for j in range(1001)))
result['d_tables']={}
for tag in ('adaptive','correlated','A','B'):
 d={(int(s),int(b)):F(int(p),int(t)) for s,b,p,t,r in map(str.split,open(P/f'parent-{tag}-accepted.tsv'))};assert len(d)==146
 b=sorted(b for s,b in d if s==0);assert len(b)==73
 dif=[i for i in b if d[0,i]!=d[1,i]]
 result['d_tables'][tag]=dict(labels=len(b),mismatches=len(dif))
 assert not dif
result['candidate_files_exist']={f:(P/f).exists() for f in ['proposal.log','proposals.json','estimates.json','vectors.i64','factors-i64le.bin','J-full.i64','overlap.tsv']}
assert not any(result['candidate_files_exist'].values())
Path('guard-check.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
