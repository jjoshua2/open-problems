"""Second program for the strip circuit: replace the two facing strip edges by random pure states of 12 spins each, run the
circuit on the full 24-spin state vector, and compare the energy of every bond with useam.seam_energy, which works from
reduced densities. Bonds, spirals and gates are laid out here from lattice coordinates, not from the other code."""
import numpy as np, itertools, useam, sys
from strip import rot
rng=np.random.default_rng(5); W=8
def rnd(n): v=rng.normal(size=[2]*n); return v/np.linalg.norm(v)
SB=[(x,W-1) for x in range(6)]+[(x,W-2) for x in(1,2,3)]+[(x,W-3) for x in(1,2,3)]
ST=[(x,W) for x in range(6)]+[(x,W+1) for x in(1,2,3)]+[(x,W+2) for x in(0,1,2)]      # rows of the next strip
pB,pT=rnd(12),rnd(12)
class Fake:
    W=W
    def rdm(S,open_,ins=()):
        top=open_[0][1]>=W-3; psi,sites=(pB,SB) if top else (pT,[(x,y-W) for x,y in ST]); phi=psi
        for p,o in ins: k=sites.index(p); phi=np.moveaxis(np.tensordot(o,phi,(1,k)),0,k)
        idx=[sites.index(p) for p in open_]; n=len(idx); rest=[k for k in range(12) if k not in idx]
        a=psi.transpose(idx+rest).reshape(2**n,-1); b=phi.transpose(idx+rest).reshape(2**n,-1); r=(a@b.T).reshape([2]*(2*n))   # bra, ket
        return r.transpose([q for i in range(n) for q in(i,n+i)]).reshape([4]*n),0.
gates=[np.linalg.qr(rng.normal(size=(16,16)))[0] for _ in range(4)]
E,err=useam.seam_energy(Fake(),gates,[rot(1),rot(-1),rot(-1)])
sites=SB+ST; psi=np.multiply.outer(pB,pT)
def act(psi,g,at):
    k=[sites.index(p) for p in at]; return np.moveaxis(np.tensordot(g.reshape([2]*8),psi,((4,5,6,7),k)),range(4),k)
b,B,T,t=W-2,W-1,W,W+1
for x in(0,2,4): psi=act(psi,gates[0],[(x,B),(x,T),(x+1,B),(x+1,T)])
for x in(1,3): psi=act(psi,gates[1],[(x,B),(x,T),(x+1,B),(x+1,T)])
for x in(1,2,3): psi=act(psi,gates[2 if x%2 else 3],[(x,b),(x,B),(x,T),(x,t)])
sx,sy,sz=np.array([[0,.5],[.5,0]]),np.array([[0,-.5j],[.5j,0]]),np.diag([.5,-.5])
def spin(x,y):   # physical spin seen from the frame that turns by 120 degrees about y per unit of colour x-y
    a=2*np.pi*((x-y)%3)/3; return [np.cos(a)*sx-np.sin(a)*sz,sy,np.sin(a)*sx+np.cos(a)*sz]
def bond(p,q):
    e=0
    for a,c in zip(spin(*p),spin(*q)):
        k,l=sites.index(p),sites.index(q); w=np.moveaxis(np.tensordot(c,psi,(1,l)),0,l); w=np.moveaxis(np.tensordot(a,w,(1,k)),0,k); e+=np.vdot(psi,w).real
    return e
seen=set(); tot=0.; edge={b,B,T,t}
for x0,y0 in itertools.product(range(0,3),range(W-3,W+3)):
    for dx,dy in((1,0),(0,1),(1,-1)):
        p,q=(x0,y0),(x0+dx,y0+dy)
        if not({y0,y0+dy}&edge) or p not in sites or q not in sites: continue
        cls=(x0%2,y0,dx,dy); inner=p[1] in edge and q[1] in edge; ec=[s[0] for s in(p,q) if s[1] in edge]
        if inner and x0 not in(1,2): continue
        if not inner and ec[0] not in(1,2): continue
        assert cls not in seen; seen.add(cls); tot+=bond(p,q)
print('bond classes',len(seen),'of',2*(3*4+2),'| circuit on state vector',tot,'| from reduced densities',E)
