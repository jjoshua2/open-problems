"""Shastry-Sutherland strips (rows of 2x2 plaquettes) joined by one eight-spin gate per vertical link between plaquettes of neighbouring strips.
Plaquette sites a=(0,2r) b=(1,2r) c=(0,2r+1) d=(1,2r+1). Links: right b-a', d-c' (g), d-a' (1); up c-a', d-b' (g), c-b' (1)."""
import sys; sys.path.insert(0,'/home/user/kag')
import net as N, su2, itertools, math, time, pickle, numpy as np, torch; from net import mat,basis,SS,T64
from sslat import SSL,strip_model,PAIR
INTRA=[(0,1),(2,3),(0,2),(1,3)]; RIGHT=[(1,0,'g'),(3,2,'g'),(3,0,'1')]; UP=[(2,0,'g'),(3,1,'g'),(2,1,'1')]
SZ=np.diag([.5,-.5]); S3=[np.array([[0,.5],[.5,0]]),SZ]
def on(n,ops):
    r=np.ones((1,1))
    for k in range(n): r=np.kron(r,ops.get(k,np.eye(2)))
    return r
def dot(n,i,j):
    x,y,z=np.array([[0,.5],[.5,0]]),np.array([[0,.5],[-.5,0]]),SZ; return on(n,{i:x,j:x})-on(n,{i:y,j:y})+on(n,{i:z,j:z})
def total_spin(n):
    """[(J, [V_M])]: orthonormal columns by total spin (doubled), one matrix per M"""
    B={0:np.ones((1,1,1))}      # J -> (states, 2^k, M)
    for k in range(n):
        C={}
        for j,v in B.items():
            for J in (j-1,j+1):
                if J<0: continue
                c=su2.cg(j,1,J); C.setdefault(J,[]).append(np.einsum('axm,msM->axsM',v,c).reshape(len(v),-1,J+1))
        B={J:np.concatenate(l) for J,l in C.items()}
    return [(J,torch.tensor(v.transpose(2,1,0).copy())) for J,v in sorted(B.items())]      # (M, 2^n, states)
def supop(X,n1,n2):
    """matrix (…,2^n,2^n) -> (…,4^n1,4^n2), one index 2*bra+ket per spin"""
    n=n1+n2; b=X.shape[:-2]; k=len(b); X=X.reshape(*b,*[2]*(2*n)); p=[k+v for i in range(n) for v in (i,n+i)]; return X.permute(*range(k),*p).reshape(*b,4**n1,4**n2)
TS=total_spin(8); ND=[v.shape[2] for _,v in TS]; NP=[m*(m-1)//2 for m in ND]
H8={'g':torch.tensor(sum(dot(8,*q) for q in INTRA)+sum(dot(8,4+i,4+j) for i,j in INTRA)+sum(dot(8,i,4+j) for i,j,w in UP if w=='g')),'1':torch.tensor(sum(dot(8,i,4+j) for i,j,w in UP if w=='1'))}
Z8=torch.tensor(np.stack([np.diag(on(8,{k:SZ})) for k in range(8)])); Z4=supop(torch.tensor(np.stack([on(4,{k:SZ}) for k in range(4)])),4,0)[...,0]
H4=supop(torch.tensor(sum(dot(4,*q) for q in INTRA)),4,0)[...,0]
def gate(R): return sum(torch.einsum('Mxa,ab,Myb->xy',v,r,v) for (_,v),r in zip(TS,R))
def rot(p):
    out=[]; i=0
    for m,k in zip(ND,NP):
        A=torch.zeros(m,m,dtype=T64)
        if k: t=torch.triu_indices(m,m,1); A=A.index_put((t[0],t[1]),p[i:i+k]); A=A-A.T
        out.append(torch.linalg.matrix_exp(A)); i+=k
    return out
class Link:
    def __init__(S,H,g): S.H,S.g=H,g; S.lat=SSL(H); S.n=2*H; S.R=H//2
    def P(S,x,r): """positions of the plaquette in column pair x"""; H=S.H; return [2*H*x+p for p in (2*r,H+2*r,2*r+1,H+2*r+1)]
    def keys(S):
        R=S.R; return {**{('h',r):S.P(0,r)+S.P(1,r) for r in range(R)},**{('v',r):S.P(0,r)+S.P(0,r+1) for r in range(R-1)}}
    def densities(S,st): return {k:st.rdm([divmod(p,S.n) for p in v]).reshape(256,256) for k,v in S.keys().items()}
    def energy(S,O,G):
        """(dimer part, square part) of the energy of one period; O[key][first plaquette, second plaquette]"""
        R=S.R; tr=N.TR; t4=torch.einsum('a,b,c,d->abcd',tr,tr,tr,tr).reshape(-1); one={r:O['h',r]@t4 for r in range(R)}; top,bot=one[R-1],one[0]; e={'1':0.,'g':0.}
        for w in '1g': e[w]=e[w]+top@supop(G.T@H8[w]@G,4,4)@bot
        X=supop(torch.einsum('xa,kx,xb->kab',G,Z8,G),4,4)      # dressed S^z of the eight spins, [spin, lower plaquette, upper plaquette]
        T,B=O['h',R-1],O['h',0]; M=T.T@X@B
        for i,j,w in RIGHT: e[w]=e[w]+3*(M[i]*X[j]).sum()+3*(M[4+i]*X[4+j]).sum()
        up=torch.einsum('l,klu->ku',top,X[4:]); low=torch.einsum('klu,u->kl',X[:4],bot)      # plaquettes at the lower and upper edge of a strip with the rest of their gate traced out
        for r in range(R-1):
            x=up if r==0 else Z4; y=low if r+1==R-1 else Z4
            for i,j,w in UP: e[w]=e[w]+3*x[i]@O['v',r]@y[j]
        for r in range(1,R-1):
            e['g']=e['g']+one[r]@H4
            for i,j,w in RIGHT: e[w]=e[w]+3*Z4[i]@O['h',r]@Z4[j]
        return e['1']/S.n,e['g']/S.n
    def total(S,O,p): d,s=S.energy(O,gate(rot(p))); return d+S.g*s
    def optimise(S,O,p,iters):
        p=p.clone().requires_grad_(True); opt=torch.optim.LBFGS([p],lr=1,max_iter=iters,history_size=40,line_search_fn='strong_wolfe',tolerance_grad=1e-8,tolerance_change=1e-11)
        def f(): opt.zero_grad(); e=S.total(O,p); e.backward(); return e
        opt.step(f); return p.detach()
