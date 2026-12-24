"""Independent exact Python checker for a 3x3 unit-filled Bose-Hubbard patch."""
import gzip,json,math
from fractions import Fraction as F
from collections import Counter
from pathlib import Path
P=Path(__file__).resolve().parent
S=tuple((r,c) for r in range(3) for c in range(3))
E=tuple((i,j) for i,(r,c) in enumerate(S) for j,(rr,cc) in enumerate(S) if i<j and abs(r-rr)+abs(c-cc)==1)
W=tuple(sum(i in e for e in E) for i in range(9))
# Independently generate dihedral transformations from rotations/reflections.
PERMS=set()
for refl in (False,True):
    for k in range(4):
        perm=[]
        for r,c in S:
            if refl:c=2-c
            for _ in range(k):r,c=c,2-r
            perm.append(3*r+c)
        PERMS.add(tuple(perm))
assert len(PERMS)==8 and len(E)==12 and sum(W)==24
POW=tuple(32**(8-i) for i in range(9))
DELTAS=tuple((i,j,POW[i]-POW[j]) for a,b in E for i,j in ((a,b),(b,a)))
def occ(n,k):
    if k==1:yield (n,);return
    for a in range(n+1):
        for tail in occ(n-a,k-1):yield (a,*tail)
def pack(s):return sum(v*p for v,p in zip(s,POW))
def canon(s):return min(tuple(s[i] for i in p) for p in PERMS)
def geometry(L):
    b=Counter();o=Counter()
    def idx(r,c):return r%L,c%L
    for r in range(L):
      for c in range(L):
        loc=[idx(r+i,c+j) for i,j in S];assert len(set(loc))==9
        for i,k in enumerate(loc):o[k]+=W[i]
        for i,j in E:b[tuple(sorted((loc[i],loc[j])))]+=1
    expected={tuple(sorted((idx(r,c),idx(r+i,c+j)))) for r in range(L) for c in range(L) for i,j in ((1,0),(0,1))}
    assert set(b)==expected and set(b.values())=={6} and set(o.values())=={24} and len(o)==L*L
def verify(r):
    U=F(str(r['U']));mu=F(str(r['mu']));floor=F(str(r['b']));N=r['N']
    # scale total inequality by 72000: U*degree/48 n(n-1), -mu(n-9)-floor and hopping -n_q/6.
    c=72000*U/48;m=72000*mu;b=72000*floor;assert all(x.denominator==1 for x in (c,m,b))
    c,m,b=map(int,(c,m,b))
    # Perron row test for one-body hopping matrix with positive vector.
    z=(12,17,12,17,24,17,12,17,12);adj=[[] for _ in S]
    for i,j in E:adj[i].append(j);adj[j].append(i)
    assert all(36*sum(z[j] for j in adj[i])<=17*6*z[i] for i in range(9))
    marginal=sorted(2*c*degree*j for j in range(N+1) for degree in W)
    tail=sum(marginal[:N])-34000*N-m*(N-9)
    assert tail>=b and marginal[N]>=34000+m
    count=0;minimum=None
    assert len(r['blocks'])==N
    for n,block in enumerate(r['blocks']):
        vals=[int(v,36) for v in block.split()];assert min(vals)>0
        seen={};weights={}
        for s in occ(n,9):
            a=canon(s)
            if a not in seen:seen[a]=vals[len(seen)]
            weights[pack(s)]=seen[a]
        assert len(seen)==len(vals) and len(weights)==math.comb(n+8,8)
        for s in occ(n,9):
            k=pack(s);v=(c*sum(x*(x-1)*w for x,w in zip(s,W))-m*(n-9)-b)*weights[k]
            for i,j,dx in DELTAS:
                if s[j]:v-=12000*s[j]*weights[k+dx]
            assert v>=0,(U,n,s,v)
            minimum=v if minimum is None else min(minimum,v);count+=1
    print(json.dumps(dict(U=str(U),count=count,tail=tail,minimum=minimum)),flush=True)
    return U,floor,count
def main():
    with gzip.open(P/'witness.json.gz','rt') as f: rows=json.load(f)
    out={};count=0
    for row in rows:
        U,floor,n=verify(row);out[U]=floor;count+=n
    assert count==2948990
    meta=json.loads((P/'metadata.json').read_text());bounds=json.loads((P/'bounds.json').read_text());assert len(meta)==len(bounds)==7
    for m,r in zip(meta,bounds):
        a=m['metadata'];N=a['n_sites'];L=math.isqrt(N);U=F(str(a['params']['U']))
        assert L*L==N and a['model']=='BoseHubbard' and a['lattice']=='square' and a['boundary']=='P' and a['params']['t']==1 and a['params']['N_b']==N
        assert a['instance_id']==r['id'] and m['sha']==r['source_blob_sha'] and F(r['lower_site'])==out[U] and F(r['lower_total'])==N*out[U] and F(r['previous_lower_site'])<out[U]
        geometry(L)
    print('PASS: 2,948,990 exact rows, four analytic tails, all seven finite geometry and metadata checks')
if __name__=='__main__':main()
