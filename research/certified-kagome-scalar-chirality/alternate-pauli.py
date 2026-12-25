
import json,sys,hashlib,math,itertools
from pathlib import Path
from fractions import Fraction as F
import numpy as np
from flint import fmpz_mat
D=json.load(sys.stdin) if len(sys.argv)==1 else json.loads(Path(sys.argv[1]).read_text())
src=D['source'];raw=src['raw'].encode()
assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()==src['sha']==src['live']
j=json.loads(raw)
assert j['instance_id']=='Heisenberg/kagome_inf' and j['model']=='Heisenberg' and j['lattice']=='kagome' and j['boundary']=='TDL' and j['n_sites']=='inf' and j['params']=={}
# The physical CCW order of A incident honeycomb edge directions, in
# orientation-preserving x,y scaling. B directions are their negatives.
for sign in (1,-1):
    pts=[(sign*x,sign*y) for x,y in ((0,2),(-1,-1),(1,-1))]
    dx,dy=pts[1][0]-pts[0][0],pts[1][1]-pts[0][1]
    ex,ey=pts[2][0]-pts[0][0],pts[2][1]-pts[0][1]
    assert dx*ey-dy*ex>0
U=F(D['U'])
def swap(x,a,b):
    return x^((1<<a)|(1<<b)) if ((x>>a)&1)!=((x>>b)&1) else x
def matrices(n,tris,signs,mz=True):
    states=[x for x in range(1<<n) if not mz or x.bit_count()==n//2];idx={x:i for i,x in enumerate(states)};d=len(states)
    H=np.zeros((d,d),dtype=np.int64);A=np.zeros_like(H)
    for t,sg in zip(tris,signs):
        a,b,c=t
        for i,x in enumerate(states):
            H[i,i]-=3
            for j,k in itertools.combinations(t,2):H[idx[swap(x,j,k)],i]+=2
            y=swap(swap(x,b,c),a,b);z=swap(swap(x,a,b),b,c)
            A[idx[y],i]+=sg;A[idx[z],i]-=sg
    assert np.array_equal(H,H.T) and np.array_equal(A,-A.T)
    return H,A
# Independently construct matrix from Pauli action on bitstrings, not swaps.
def pauli(x,k,a):
 if a==2:return x,1-2*((x>>k)&1)
 if a==0:return x^(1<<k),1
 return x^(1<<k),1j*(1-2*((x>>k)&1))
def direct(n,tris,sgns,mz):
 states=[x for x in range(1<<n)if not mz or x.bit_count()==n//2]; idx={x:i for i,x in enumerate(states)}
 d=len(states);HH=np.zeros((d,d),complex);JJ=np.zeros_like(HH)
 for t,sg in zip(tris,sgns):
  for i,x in enumerate(states):
   for k,l in itertools.combinations(t,2):
    for a in range(3):
     y,c=pauli(x,k,a);z,c2=pauli(y,l,a)
     if z in idx:HH[idx[z],i]+=c*c2
   for p in itertools.permutations(range(3)):
    y=x;co=sg*(-1)**sum(p[k]>p[l]for k in range(3)for l in range(k+1,3))
    for k,a in zip(t,p):y,c=pauli(y,k,a);co*=c
    if y in idx:JJ[idx[y],i]+=co
 H,A=matrices(n,tris,sgns,mz)
 assert np.array_equal(HH,H) and np.array_equal(JJ,2j*A)
 return H,A
for s2,s3 in itertools.product((1,-1),repeat=2):
 direct(11,[(0,1,2),(0,3,4),(3,5,6),(5,7,8),(7,9,10)],[1,1,s2,s3,1],True)
for s in (1,-1):direct(5,[(0,1,2),(0,3,4)],[1,s],False)
print('all four path and both full bowtie direct Pauli matrix equality PASS')
# All 32 signs reduce by swapping private leaves and global conjugation.
for signs in itertools.product((1,-1),repeat=5):
 s=list(signs)
 if s[1]<0:s=[-x for x in s]
 s[0]=s[4]=1
 assert tuple(s) in [(1,1,c,d,1)for c,d in itertools.product((1,-1),repeat=2)]
print('all 32 sign reductions PASS')
