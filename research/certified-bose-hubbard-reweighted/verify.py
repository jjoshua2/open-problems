"""Verify all finite Bose-Hubbard lower floors, integer arithmetic only."""
from fractions import Fraction as F
from collections import Counter
from pathlib import Path
import json,math
here=Path(__file__).resolve().parent
def states(n,k):
    if k==1: yield (n,)
    else:
        for j in range(n+1):
            for r in states(n-j,k-1): yield (j,*r)
P=((0,1,2,3,4,5),(3,4,5,0,1,2),(2,1,0,5,4,3),(5,4,3,2,1,0))
def key(s):return min(",".join(str(s[i]) for i in p) for p in P)
edges=[(3*x+y,3*x+y+1,1170) for x in range(2) for y in range(2)]
edges += [(y,y+3,c) for y,c in enumerate((1080,1160,1080))]
onsite=(750,1000,750,750,1000,750)
def check(r):
    u,m,b,n0=(r[k] for k in ("u","m","b","n0"))
    assert u>0 and n0>=1 and len(r["weights"])==n0
    assert 1080*20+1170*29<=55600 and 1160*29+2*1170*20<=80620
    Q=lambda n:1500*u*(n-3)**2-13750*u-764500*n-1100*m*(n-6)
    slack=Q(n0)-11*b
    slope=3000*u*(n0-3)-764500-1100*m
    assert slack>=0 and slope>=0
    count=0
    for n,block in enumerate(r["weights"]):
        S=list(states(n,6))
        names=list(dict.fromkeys(map(key,S)))
        vals=[int(x,36) for x in block.split()]
        assert len(vals)==len(names) and min(vals)>0
        W=dict(zip(names,vals))
        for s in S:
            v=(u*sum(k*x*(x-1) for k,x in zip(onsite,s))-100*m*(n-6)-b)*W[key(s)]
            for i,j,c in edges:
                for p,q in ((i,j),(j,i)):
                    if s[q]:
                        t=list(s);t[p]+=1;t[q]-=1
                        v-=25*c*s[q]*W[key(t)]
            assert v>=0,(u,n,s)
            count+=1
    print(u,b,n0,count,slack,slope)
    return F(b,100000),count
def cover(L):
    assert L>=4
    idx=lambda x,y:(x%L,y%L)
    site=Counter();bond=Counter()
    for x in range(L):
        for y in range(L):
            for rotated in (False,True):
                local=[idx(x+j,y-i) if rotated else idx(x+i,y+j) for i in range(2) for j in range(3)]
                assert len(set(local))==6
                for a,k in zip(local,onsite):site[a]+=k
                for a,b,c in edges:bond[tuple(sorted((local[a],local[b])))]+=c
    expected={tuple(sorted((idx(x,y),idx(x+i,y+j)))) for x in range(L) for y in range(L) for i,j in ((1,0),(0,1))}
    assert set(bond)==expected and len(bond)==2*L*L and set(bond.values())=={8000}
    assert len(site)==L*L and set(site.values())=={10000}
def main():
    floors={};count=0
    for suffix in ("a","b","c"):
        for r in json.loads((here/f"witness_{suffix}.json").read_text())["rows"]:
            v,n=check(r);floors[r["u"]]=v;count+=n
    assert count==30394
    meta=json.loads((here/"metadata.json").read_text())
    rows=json.loads((here/"bounds.json").read_text())
    for m,r in zip(meta,rows):
        x=m["metadata"]; n=x["n_sites"];L=math.isqrt(n)
        assert L*L==n and x["model"]=="BoseHubbard" and x["lattice"]=="square" and x["boundary"]=="P"
        assert x["params"]["N_b"]==n and x["params"]["t"]==1 and 10*F(str(x["params"]["U"]))==r["U10"]
        assert x["instance_id"]==r["id"] and m["sha"]==r["source_blob_sha"]
        cover(L)
        assert F(r["lower_site"])==floors[r["U10"]]
        assert F(r["lower_total"])==n*floors[r["U10"]]
    assert len(rows)==8
    print("PASS: 30394 integer inequalities, five tails and all eight finite geometry/metadata rows")
if __name__=="__main__":main()
