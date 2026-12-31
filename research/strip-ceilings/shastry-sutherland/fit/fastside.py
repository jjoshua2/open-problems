"""the side term of qg.py with its derivatives written out (the strip densities are constants)"""
import torch, numpy as np
import qg
from qg import OFF,PC,SZ_
def groups(q): return {int(c):slice(int(np.flatnonzero(q==c)[0]),int(np.flatnonzero(q==c)[-1])+1) for c in np.unique(q)}
class Const:
    def __init__(S,Mm,Mp,la,lc,lb,ld):
        """Mm[r; i,j; t], Mp[s; i,j; s']"""
        S.la,S.lc,S.lb,S.ld=la,lc,lb,ld; Mt=Mp.permute(3,1,2,0)
        cut=lambda M,left,right: {(c,i,j,t): M[l][:,PC[i],PC[j]][...,r].reshape(l.stop-l.start,-1).contiguous() for c,l in left.items() for t,r in right.items() for i in range(5) for j in range(5)}
        S.W=cut(Mm,la,lb); S.U=cut(Mt,ld,lc); S.shape=(Mm.shape[0],Mm.shape[3],Mp.shape[0],Mp.shape[3])
def subs(N1,N2):
    r=0; out=[]
    for al in range(5):
        i=al-N1
        if not 0<=i<5: continue
        c=0
        for be in range(5):
            j=be-N2
            if not 0<=j<5: continue
            out.append((al,i,be,j,slice(r,r+SZ_[al]*SZ_[i]),slice(c,c+SZ_[be]*SZ_[j]))); c+=SZ_[be]*SZ_[j]
        r+=SZ_[al]*SZ_[i]
    return out,r,c
SUB={(a,b):subs(a,b) for a in range(-4,5) for b in range(-4,5)}
def split(A,left,right):
    """A[r,s,a,b] -> {(c, al, be, cs): matrix [s a b ; r]}"""
    return {(c,al,be,s): A[l][:,r][:,:,PC[al],PC[be]].reshape(l.stop-l.start,-1).T.contiguous() for c,l in left.items() for s,r in right.items() for al in range(5) for be in range(5)}
def build(A,B,cs,ct,ns,nt,N1,N2):
    sub,nr,nc=SUB[N1,N2]; X=torch.zeros(nr,nc,ns*nt,dtype=qg_dt(A))
    for al,i,be,j,R,C in sub:
        k=(-cs+al-be,al,be,cs)
        if k in A: X[R,C]=(A[k]@B[k[0],i,j,ct]).reshape(ns,SZ_[al],SZ_[be],SZ_[i],SZ_[j],nt).permute(1,3,2,4,0,5).reshape(R.stop-R.start,C.stop-C.start,ns*nt)
    return X
def qg_dt(A): return next(iter(A.values())).dtype
def back(X,B,G,cs,ct,ns,nt,N1,N2):
    for al,i,be,j,R,C in SUB[N1,N2][0]:
        k=(-cs+al-be,al,be,cs)
        if k in G: G[k]+=X[R,C].reshape(SZ_[al],SZ_[i],SZ_[be],SZ_[j],ns,nt).permute(4,0,2,1,3,5).reshape(ns*SZ_[al]*SZ_[be],-1)@B[k[0],i,j,ct].T
def merge(G,shape,left,right):
    A=torch.zeros(shape,dtype=qg_dt(G))
    for (c,al,be,s),g in G.items(): l,r=left[c],right[s]; A[l,r,PC[al],PC[be]]=g.T.reshape(l.stop-l.start,r.stop-r.start,SZ_[al],SZ_[be])
    return A
class Side(torch.autograd.Function):
    @staticmethod
    def forward(ctx,Y,Z,cst,*K):
        need=ctx.needs_input_grad[0]; Zt=Z.transpose(0,1); y=split(Y,cst.la,cst.lc); z=split(Zt,cst.ld,cst.lb); gy={k:torch.zeros_like(v) for k,v in y.items()} if need else 0; gz={k:torch.zeros_like(v) for k,v in z.items()} if need else 0; gK=[torch.zeros_like(k) for k in K]; tot=0.
        for cs,s_ in cst.lc.items():
            for ct,t_ in cst.lb.items():
                ns,nt=s_.stop-s_.start,t_.stop-t_.start; P=ns*nt
                for n in range(9):
                    m=n+ct-cs
                    if not 0<=m<9: continue
                    W=build(y,cst.W,cs,ct,ns,nt,n-4,m-4); U=build(z,cst.U,ct,cs,nt,ns,4-n,4-m); a,b=W.shape[:2]; c,d=U.shape[:2]; U=U.reshape(c,d,nt,ns).transpose(2,3).reshape(c,d,P)
                    x=(K[n].T@W.reshape(a,-1)).reshape(c,b,P); xt=x.permute(1,0,2).reshape(b,-1); V=(K[m].T@xt).reshape(d,c,P)                     # V[d,c,P]
                    Ut=U.permute(1,0,2).reshape(d,-1).contiguous(); tot+=float(torch.dot(V.reshape(-1),Ut.reshape(-1)))
                    if need:
                        gK[m]+=xt@Ut.T; T=(K[m]@Ut).reshape(b,c,P).permute(1,0,2).reshape(c,-1); gK[n]+=W.reshape(a,-1)@T.T; T=(K[n]@T).reshape(a,b,P); back(T,cst.W,gy,cs,ct,ns,nt,n-4,m-4)
                        V=V.permute(1,0,2).reshape(c,d,ns,nt).transpose(2,3).reshape(c,d,P); back(V,cst.U,gz,ct,cs,nt,ns,4-n,4-m)
        if need: ctx.g=(merge(gy,Y.shape,cst.la,cst.lc),merge(gz,Zt.shape,cst.ld,cst.lb).transpose(0,1),gK)
        return torch.tensor(tot,dtype=Y.dtype)
    @staticmethod
    def backward(ctx,g): gy,gz,gK=ctx.g; return (g*gy,g*gz,None,*[g*k for k in gK])
