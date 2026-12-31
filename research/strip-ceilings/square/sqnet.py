"""square lattice, turned frame: strips of H rows, circuits of charge-conserving gates across the seam, energy by light cones"""
import u1seam; from u1seam import St,optimise,Mpo,tolist,neel_strings
import net; from net import *
from u1seam import St,SO,TR,T64; net.SO=SO; NEG=-sum(torch.outer(o.reshape(4),o.reshape(4)) for o in SO); net.SS=NEG
class Square:
    def __init__(S,H): S.H=H; S.loc=[(x,y,0) for x in (0,1) for y in range(H)]; S.idx={s:i for i,s in enumerate(S.loc)}; S.n=2*H
    def where(S,s): x,y,_=s; return y//S.H,x*S.H+y%S.H
    def site(S,k,p): x,y=divmod(p,S.H); return (x,y+k*S.H,0)
    def bonds(S): return [b for x in (0,1) for y in range(S.H) for b in (((x,y,0),(x+1,y,0)),((x,y,0),(x,y+1,0)))]
def gens(sites):
    """real antisymmetric matrices conserving the staggered charge, by the parity of the sites"""
    n=len(sites); s=[1 if (x+y)%2==0 else -1 for x,y,_ in sites]; q=np.array([sum(s[k]*(1-2*((i>>(n-1-k))&1)) for k in range(n)) for i in range(2**n)])
    i,j=np.nonzero(np.triu(q[:,None]==q[None],1)); return i,j
class SNet(Net):
    def __init__(S,lat,layers): super().__init__(lat,layers); S.gs=[gens(layers[i][j]) for i,j in S.gid]
    def gates(S,th):
        G=[]
        for t,(i,j),n in zip(th,S.gs,S.gn):
            K=torch.zeros(2**n,2**n,dtype=T64).index_put((torch.as_tensor(i),torch.as_tensor(j)),t.double()); G.append(torch.linalg.matrix_exp(K-K.T))
        return G
    def start(S,noise=.02,seed=0): g=torch.Generator().manual_seed(seed); return [noise*torch.randn(len(i),dtype=T64,generator=g) for i,j in S.gs]
    def densities(S,st):
        O={}; H=S.lat.H
        for k in sorted(S.need,key=lambda k:-len(k)):
            q=next((q for q in O if set(k)<=set(q)),None)
            if q is not None and len(q)<=len(k)+3:
                X=O[q]
                for i in reversed(range(len(q))):
                    if q[i] not in k: X=torch.tensordot(X,TR,dims=([i],[0]))
                O[k]=X
            else: O[k]=st.rdm([divmod(p,H) for p in k])
        return O
    def plain_energy(S,st):
        H=S.lat.H; return sum(st.pair(divmod(p,H),divmod(q,H)) for k,p,q in S.plain)
def circuit(name,H):
    b,B,T,t=H-2,H-1,H,H+1
    P=lambda c,rows=(B,T): [(c+x,y,0) for x in (0,1) for y in rows]
    V=[[(x,y,0) for y in (b,B,T,t)] for x in (0,1)]
    g,f=[P(0)],[P(1)]; hi=lambda c:[P(c,(b,B)),P(c,(T,t))]; six=lambda c:[P(c,(b,B,T,t)) ]
    V6=[[(x,y,0) for y in (b-1,b,B,T,t,t+1)] for x in (0,1)]
    d=dict(gfv=[g,f,V],gfgfv=[g,f,g,f,V],gfvgf=[g,f,V,g,f],vgfv=[V,g,f,V],hgfv=[hi(0),g,f,V],hhgfv=[hi(0),hi(1),g,f,V],gfvh=[g,f,V,hi(0)],gfw=[g,f,V6],gfvhh=[g,f,V,hi(0),hi(1)])
    return d[name]
