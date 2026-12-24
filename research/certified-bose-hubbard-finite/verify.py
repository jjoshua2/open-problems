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
edges=[(3*x+y,3*x+y+1,3) for x in range(2) for y in range(2)]
edges += [(y,y+3,4) for y in range(3)]
def check(r):
    u,m,b,n0=(r[k] for k in ("U10","m","b","tailStart"))
    assert u>0 and n0>=1 and len(r["weights"])==n0
    A,M=5000*u,3600*m
    assert 8*1061**2>3000**2
    slack=A*(n0*n0-6*n0)-2473200*n0-M*(n0-6)-36*b
    slope=A*(2*n0-6)-2473200-M
    assert slack>=0 and slope>=0
    count=0
    for n,block in enumerate(r["weights"]):
        S=list(states(n,6))
        names=list(dict.fromkeys(map(key,S)))
        vals=[int(x,36) for x in block.split()]
        assert len(vals)==len(names) and min(vals)>0
        W=dict(zip(names,vals))
        for s in S:
            v=(10000*u*sum(x*(x-1) for x in s)-1200*m*(n-6)-12*b)*W[key(s)]
            for i,j,c in edges:
                for p,q in ((i,j),(j,i)):
                    if s[q]:
                        t=list(s);t[p]+=1;t[q]-=1
                        v-=100000*c*s[q]*W[key(t)]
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
            local=[idx(x+i,y+j) for i in range(2) for j in range(3)]
            assert len(set(local))==6
            site.update(local)
            for a,b,c in edges:bond[tuple(sorted((local[a],local[b])))]+=c
    expected={tuple(sorted((idx(x,y),idx(x+i,y+j)))) for x in range(L) for y in range(L) for i,j in ((1,0),(0,1))}
    assert set(bond)==expected and len(bond)==2*L*L and set(bond.values())=={12}
    assert len(site)==L*L and set(site.values())=={6}
def main():
    floors={};count=0
    for suffix in ("a","b"):
        for r in json.loads((here/f"witness_{suffix}.json").read_text())["rows"]:
            v,n=check(r);floors[r["U10"]]=v;count+=n
    assert count==26026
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
    print("PASS: 26026 integer inequalities, five tails and all eight finite geometry/metadata rows")
if __name__=="__main__":main()
