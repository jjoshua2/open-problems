"""Independent frozen 2x4 Bose-Hubbard exact witness replay. No float solver."""
import gzip, json, math
from fractions import Fraction as F
from collections import Counter
from pathlib import Path
P=Path(__file__).resolve().parent
C=(50,75,75,50,50,75,75,50) # exact U10 coefficient after scaling by 10000
E=tuple([(r*4+c,r*4+c+1) for r in range(2) for c in range(3)]+[(c,c+4) for c in range(4)])
PERMS=((0,1,2,3,4,5,6,7),(3,2,1,0,7,6,5,4),(4,5,6,7,0,1,2,3),(7,6,5,4,3,2,1,0))
def occ(n,k):
    if k==1:
        yield (n,);return
    for first in range(n+1):
        for rest in occ(n-first,k-1): yield (first,*rest)
def pack(s):
    k=0
    for v in s:k=16*k+v
    return k
def canon(s):
    return min(pack(tuple(s[i] for i in p)) for p in PERMS)
POW=tuple(16**(7-i) for i in range(8))
DIRECT=tuple((p,q,POW[p]-POW[q]) for a,b in E for p,q in ((a,b),(b,a)))
def verify(row):
    u=int(10*F(str(row['U'])));m=int(1000*F(str(row['mu'])));b=int(10000*F(str(row['b'])));N=row['N']
    assert u>0 and N<=16 and len(row['blocks'])==N
    assert 40*(8+13)<=21*5*8 and 40*(8+2*13)<=21*5*13
    marg=sorted(2*j*c*u for j in range(N+1) for c in C)
    tail=sum(marg[:N])-5250*N-10*m*(N-8)
    assert tail>=b and marg[N]>=5250+10*m
    count=0; minimum=None
    for n,block in enumerate(row['blocks']):
        seen={};weights={}
        values=[int(x,36) for x in block.split()]
        idx=0
        assert all(v>0 for v in values)
        for s in occ(n,8):
            k=canon(s)
            if k not in seen:
                seen[k]=values[idx];idx+=1
            weights[pack(s)]=seen[k]
        assert idx==len(values)
        for s in occ(n,8):
            k=pack(s)
            z=(u*sum(c*x*(x-1) for c,x in zip(C,s))-10*m*(n-8)-b)*weights[k]
            for p,q,dk in DIRECT:
                if s[q]: z-=2000*s[q]*weights[k+dk]
            assert z>=0,(u,n,s)
            minimum=z if minimum is None or z<minimum else minimum
            count+=1
    print(json.dumps(dict(U10=u,m=m,b=b,count=count,tail=tail,next_marginal=marg[N],minimum=minimum)),flush=True)
    return F(b,10000),count
def geometry(L):
    idx=lambda x,y:(x%L,y%L)
    bond=Counter();site=Counter()
    for x in range(L):
        for y in range(L):
            for r in (0,1):
                local=[idx(x+j,y-i) if r else idx(x+i,y+j) for i in range(2) for j in range(4)]
                assert len(set(local))==8
                for a,c in zip(local,C):site[a]+=c
                for i,j in E:bond[tuple(sorted((local[i],local[j])))]+=1
    expected={tuple(sorted((idx(x,y),idx(x+i,y+j)))) for x in range(L) for y in range(L) for i,j in ((1,0),(0,1))}
    assert set(bond)==expected and set(bond.values())=={10}
    assert len(site)==L*L and set(site.values())=={1000}
def main():
    with gzip.open(P/'witness.json.gz','rt') as f: rows=json.load(f)
    values={};count=0
    for row in rows:
        floor,k=verify(row);values[int(10*F(str(row['U'])))]=floor;count+=k
    assert count==943806
    meta=json.loads((P/'metadata.json').read_text());bounds=json.loads((P/'bounds.json').read_text())
    assert len(meta)==len(bounds)==8
    for m,r in zip(meta,bounds):
        x=m['metadata'];N=x['n_sites'];L=math.isqrt(N)
        assert L*L==N and x['model']=='BoseHubbard' and x['lattice']=='square' and x['boundary']=='P'
        assert x['params']['t']==1 and x['params']['N_b']==N and int(10*F(str(x['params']['U'])))==r['U10']
        assert x['instance_id']==r['id'] and m['sha']==r['source_blob_sha']
        floor=values[r['U10']]
        assert F(r['lower_site'])==floor and F(r['lower_total'])==N*floor and F(r['previous_lower_site'])<floor
        geometry(L)
    print("PASS: 943806 integer inequalities, five exact infinite occupation tails and all eight source/geometry rows")
if __name__=='__main__':main()

