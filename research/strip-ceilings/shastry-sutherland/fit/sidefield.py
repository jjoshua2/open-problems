"""the side term with derivatives with respect to everything, the densities of the strips included (for the field on the strip)"""
import torch
from fastside import *
import qg
def cutM(M,left,right): return {(c,i,j,t): M[l][:,PC[i],PC[j]][...,r].reshape(l.stop-l.start,-1).contiguous() for c,l in left.items() for t,r in right.items() for i in range(5) for j in range(5)}
def backB(X,A,G,cs,ct,ns,nt,N1,N2):
    for al,i,be,j,R,C in SUB[N1,N2][0]:
        k=(-cs+al-be,al,be,cs)
        if k in A: G[k[0],i,j,ct]+=A[k].T@X[R,C].reshape(SZ_[al],SZ_[i],SZ_[be],SZ_[j],ns,nt).permute(4,0,2,1,3,5).reshape(ns*SZ_[al]*SZ_[be],-1)
def mergeM(G,shape,left,right,like):
    M=like.new_zeros(shape)
    for (c,i,j,t),g in G.items(): l,r=left[c],right[t]; M[l,PC[i],PC[j],r]=g.reshape(l.stop-l.start,SZ_[i],SZ_[j],r.stop-r.start)
    return M
class SideF(torch.autograd.Function):
    @staticmethod
    def forward(ctx,Y,Z,Mm,Mp,sl,*K):
        la,lc,lb,ld=sl; Zt=Z.transpose(0,1); Mt=Mp.permute(3,1,2,0); y=split(Y,la,lc); z=split(Zt,ld,lb); w=cutM(Mm,la,lb); u=cutM(Mt,ld,lc); zero=lambda d: {k:torch.zeros_like(v) for k,v in d.items()}; gy,gz,gw,gu=map(zero,(y,z,w,u)); tot=0.; nw,nu=ctx.needs_input_grad[2:4]
        for cs,s_ in lc.items():
            for ct,t_ in lb.items():
                ns,nt=s_.stop-s_.start,t_.stop-t_.start; P=ns*nt
                for n in range(9):
                    m=n+ct-cs
                    if not 0<=m<9: continue
                    W=build(y,w,cs,ct,ns,nt,n-4,m-4); U=build(z,u,ct,cs,nt,ns,4-n,4-m); a,b=W.shape[:2]; c,d=U.shape[:2]; U=U.reshape(c,d,nt,ns).transpose(2,3).reshape(c,d,P)
                    x=(K[n].T@W.reshape(a,-1)).reshape(c,b,P); xt=x.permute(1,0,2).reshape(b,-1); V=(K[m].T@xt).reshape(d,c,P); Ut=U.permute(1,0,2).reshape(d,-1).contiguous(); tot+=float(torch.dot(V.reshape(-1),Ut.reshape(-1)))
                    T=(K[m]@Ut).reshape(b,c,P).permute(1,0,2).reshape(c,-1); T=(K[n]@T).reshape(a,b,P); back(T,w,gy,cs,ct,ns,nt,n-4,m-4)
                    if nw: backB(T,y,gw,cs,ct,ns,nt,n-4,m-4)
                    V=V.permute(1,0,2).reshape(c,d,ns,nt).transpose(2,3).reshape(c,d,P); back(V,u,gz,ct,cs,nt,ns,4-n,4-m)
                    if nu: backB(V,z,gu,ct,cs,nt,ns,4-n,4-m)
        ctx.g=(merge(gy,Y.shape,la,lc),merge(gz,Zt.shape,ld,lb).transpose(0,1),mergeM(gw,Mm.shape,la,lb,Mm) if nw else None,mergeM(gu,Mt.shape,ld,lc,Mt).permute(3,1,2,0) if nu else None); return torch.tensor(tot,dtype=Y.dtype)
    @staticmethod
    def backward(ctx,g): return (*[None if v is None else g*v for v in ctx.g],None,*[None]*9)
