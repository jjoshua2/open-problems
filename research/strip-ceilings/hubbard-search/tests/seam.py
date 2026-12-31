"""Seam energy against an explicit ten-site calculation: two mirror-image five-site clusters (one row of four, one site of the next row), gates as
exponentials of fermion operators, W = 4 with the ring closed. seam.py seed"""
from common import *; import numpy as np, math
import scipy.sparse as sp, scipy.sparse.linalg as sla
m=load(); m.W=4; AN,PJ,I4,PAR,SOP=m.AN,m.PJ,m.I4,m.PAR,m.SOP; coefficients=m.coefficients
def ferm(n):
    out=[]
    for i in range(n):
        o=[]
        for z in (0,1):
            x=sp.identity(1)
            for j in range(n): x=sp.kron(x,PJ if j<i else AN[z] if j==i else I4,format='csr')
            o.append(x.tocsr())
        out.append(o)
    return out
T=lambda f,i,j: sum(f[i][z].T@f[j][z] for z in (0,1))
def gen(f,s,th):
    K=0; t=iter(th); num=lambda i: sum(f[i][z].T@f[i][z] for z in (0,1))
    for a in range(4):
        for b in range(4):
            if a<b: X=T(f,s[a],s[b]); K=K+next(t)*X; Y=f[s[a]][0].T@f[s[a]][1].T@f[s[b]][1]@f[s[b]][0]; K=K+next(t)*Y
            for c in range(4):
                if c not in (a,b) and a<b: K=K+next(t)*num(s[c])@T(f,s[a],s[b])
                if a<b<c: K=K+next(t)*T(f,s[a],s[b])@T(f,s[b],s[c])
    return K-K.T
def wpath(p): return math.prod(m.size2(a,SOP[a][0]) for a,_ in p)
def parity(n):
    p=np.zeros(1,int)
    for _ in range(n): p=(p[:,None]+PAR[None,:]).reshape(-1)%2
    return p
class Fake:
    def __init__(S,b,x):
        """b: vector on (b0..b3,s), s the neighbour of column x"""
        rho4=(b.reshape(256,4)@b.reshape(256,4).T); g=coefficients(rho4,4); S.c={p:(v*wpath(p),0.) for p,v in g.items()}; S.v={}; S.memo={}
        for c0 in (0,2):
            for y in (c0,c0+1):
                g={}
                if y==x:
                    t=b.reshape(16,16,4) if c0==0 else b.reshape(16,16,4).transpose(1,0,2)
                    if c0==0: t=t*(1-2*(parity(2)[None,:,None]*PAR[None,None,:]))      # s moved past the sites 2, 3
                    t=t.transpose(0,2,1).reshape(64,16); g=coefficients(t@t.T,3,'D')
                full={p:0. for p in ref}; full.update({p:v*wpath(p) for p,v in g.items()}); S.v[c0,c0+1,4+y]={p:(v,0.) for p,v in full.items()}
    def cluster(S,c): return S.c
    def vertical(S): return S.v
rng=np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 0); f5=ferm(5); f10=ferm(10); f4=ferm(4)
ref=list(coefficients(np.kron(rng.normal(size=(16,16)),np.ones((4,4))),3,'D'))
for x in range(4):
    t=rng.normal(size=20); H=sum(-(1+.5*t[i*5+j-5])*(T(f5,i,j)+T(f5,j,i)) for i in range(4) for j in range(i+1,5))+4*sum(f5[i][0].T@f5[i][0]@f5[i][1].T@f5[i][1] for i in range(5))+sum(.7*t[15+i]*(f5[i][0].T@f5[i][0]+f5[i][1].T@f5[i][1]) for i in range(5))
    nu_=sum(f5[i][0].T@f5[i][0] for i in range(5)); nd=sum(f5[i][1].T@f5[i][1] for i in range(5)); H=H+50*((nu_-2*sp.identity(1024))@(nu_-2*sp.identity(1024))+(nd-2*sp.identity(1024))@(nd-2*sp.identity(1024)))
    Sp=sum(f5[i][0].T@f5[i][1] for i in range(5)); H=H+20*(Sp.T@Sp); w,b=np.linalg.eigh(H.toarray()); b=b[:,0]; assert np.linalg.norm(Sp@b)<1e-9 and w[1]-w[0]>1e-3
    B=b.reshape([4]*5); p=np.zeros((4,)*5,int); s=np.zeros((4,)*5,int)          # mirror image: sites in reversed order (s, a0..a3), a_c the image of b_{3-c}
    for i in range(5): q=PAR.reshape([4 if j==i else 1 for j in range(5)]); s=s+p*q; p=p+q
    a=(B*(-1.)**s).transpose(4,3,2,1,0).reshape(-1)
    psi=np.kron(a,b); th=[rng.normal(size=40)*.15 for _ in (0,1)]; G=[]
    for p in (0,1):      # plaquette p: a = sites 1+2p, 2+2p, b = 5+2p, 6+2p
        psi=sla.expm_multiply(gen(f10,(1+2*p,2+2*p,5+2*p,6+2*p),th[p]),psi); K=gen(f4,(0,1,2,3),th[p]).toarray(); X=np.eye(256); Y=np.eye(256)
        for k in range(1,30): Y=Y@K/k; X=X+Y
        G.append(X)
    hop=[(1+c,5+c) for c in range(4)]+[(1+c,1+(c+1)%4) for c in range(4)]+[(5+c,5+(c+1)%4) for c in range(4)]+[(0,1+3-x),(5+x,9)]
    HS=sum(-(T(f10,i,j)+T(f10,j,i)) for i,j in hop)+8*sum(f10[i][0].T@f10[i][0]@f10[i][1].T@f10[i][1] for i in range(1,9)); direct=float(psi@(HS@psi)); e,err,_=m.seam_energy(G,Fake(b,x)); print('column',x,'direct %.12f formula %.12f difference %.1e bound %.1e'%(direct,e,direct-e,err),'norm',float(psi@psi),flush=True)
