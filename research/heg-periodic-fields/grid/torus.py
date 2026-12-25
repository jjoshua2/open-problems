"""Closed-shell finite-size controls and exact symmetry between the two N=64 twists."""
from itertools import product
from scipy.special import erfc
import numpy as np
from plane import bank,data
from order import geometry
from joint2 import trial
from initial import label
from verify import save


def free(key):
    d=data(key)
    n=d["n"]
    L,groups,_,_=geometry(n)
    A=np.linalg.det(L)
    B=2*np.pi*np.linalg.inv(L.T)
    t=np.array([1,d["tw"]])
    h=np.array(list(product(range(-24,25),repeat=2)))
    k=(h+t/2)@B
    order=np.argsort((k*k).sum(1))
    gap=np.linalg.norm(k[order[n]])-np.linalg.norm(k[order[n-1]])
    assert gap>1.e-8
    k=k[order[:n]]
    occ=h[order[:n]]
    def canon(p):
        return sorted(map(tuple,np.round(p,10)))
    u=np.asarray(d["occupied"])
    assert canon(k)==canon(np.vstack([u,-u]))
    kinetic=(k*k).sum()/(2*n)
    h=h[(h!=0).any(1)]
    r=np.linalg.norm(h@L,axis=1)
    q=np.linalg.norm(h@B,axis=1)
    def mad(a):
        return ((erfc(a*r)/r).sum() + 2*np.pi/A*(erfc(q/(2*a))/q).sum()
                -2*a/np.sqrt(np.pi)-2*np.sqrt(np.pi)/(a*A))
    m=mad(3.5/np.sqrt(A))
    check=abs(m-mad(5.7/np.sqrt(A)))
    assert check<1.e-11
    # Ordered exchange pairs and a second count from occupation shifts.
    norm=np.linalg.norm(k[:,None]-k[None,:],axis=2)
    exchange=-np.pi/(A*n)*(1/norm[norm>0]).sum()
    hset=set(map(tuple,occ))
    def ct(v):
        return sum(tuple(z) in hset for z in occ+v)
    alt=-np.pi/(A*n)*sum(ct(v)/u for v,u in zip(h,q) if u<2*np.linalg.norm(k,axis=1).max()+1.e-8)
    assert abs(alt-exchange)<1.e-11
    structure={}
    for name,vec in groups.items():
        modes=np.rint(vec@np.linalg.inv(B)).astype(int)
        structure[name]=np.mean([1-ct(v)/n for v in modes])/n
    v=exchange+.5*m
    return dict(kinetic=kinetic,shellGap=gap,madelung=m,madelungError=check,
                exchange=exchange,exchangeError=abs(alt-exchange),potential=v,
                braggAndOtherSOverN=structure,
                free={r:1e6*(kinetic/r**2+v/r) for r in range(30,34)},
                deltaK={r:1e6*(kinetic-1)/r**2 for r in range(30,34)},
                deltaV={r:1e6*(v+8/(3*np.pi))/r for r in range(30,34)})


def rotation(phase,r,stage):
    keys=[label(phase,64,r,stage)+t for t in ("10","11")]
    d,e=map(data,keys)
    a,b=trial(d,d["fit"]),trial(e,e["fit"])
    R=np.array([[.5,np.sqrt(.75)],[-np.sqrt(.75),.5]])
    J=np.array([[0,1],[-1,1]])
    np.testing.assert_allclose(a.L@R,J@b.L,atol=1.e-12)
    assert np.array_equal((J@[1,1])%2,[1,0])
    # Rotate several chains, preserving all displacement fields and density factors.
    x=bank("day/"+keys[0])[0][:,::480].reshape(-1,64,2)
    z,w=a.ev(x,2),b.ev(x@R,2)
    rel=z[:,1]*w[:,1]
    assert np.ptp(rel)==0 and abs(rel[0])==1
    g=z[:,5:].reshape(-1,64,2)@R
    diffs=dict(log=abs(z[:,0]-w[:,0]).max(),sign=rel[0],
               grad=abs(g.reshape(len(x),-1)-w[:,5:]).max(),
               kinetic=abs(a.kinetic(z)-b.kinetic(w)).max(),V=abs(z[:,4]-w[:,4]).max())
    assert max(diffs[k] for k in ("log","grad","kinetic","V"))<1.e-5,diffs
    return diffs


if __name__=="__main__":
    f={f"{n}t1{t}":free(f"gridG{n}r30A1{t}") for n in (64,128) for t in (0,1)}
    for k,d in f.items():
        print(k,d["free"][30],d["deltaK"][30],d["deltaV"][30],flush=True)
    rot={p+str(r):rotation(p,r,"T") for p in "GC" for r in range(30,34)}
    save("torus",dict(free=f,rotation64=rot))
