import torch, numpy as np, math
from strip import OPS,rot,NEEL,MS,Model,Strip,optimise
torch.set_num_threads(int(__import__('os').environ.get('TH','1'))); T64=torch.float64
SO=[torch.tensor(o,dtype=T64) for o in OPS]
class State:
    """uniform strip state; expectation values with open physical legs"""
    def __init__(S,AL,C,iters=400,dt=torch.float64):
        S.W=len(AL); S.A=[]
        for a in AL:
            a=np.asarray(a,float); l,r=a.shape[1:]; q=np.linalg.qr(a.reshape(2*l,r))[0]; g=np.sign((q*a.reshape(2*l,r)).sum(0)); S.A.append(torch.tensor((q*g).reshape(2,l,r),dtype=dt))
        C=torch.tensor(np.asarray(C,float),dtype=dt); R=C@C.T; R/=R.trace()
        for k in range(iters):
            N=R
            for a in reversed(S.A): N=a[0]@N@a[0].T+a[1]@N@a[1].T
            N=(N+N.T)/2; N/=N.trace(); d=(N-R).norm(); R=N
            if d<1e-10: break
        S.R=R; S.m=len(R)
    def env(S,sites,rev):
        """matrices for the open legs of consecutive block; sites: list over positions of None|'o'|operator"""
    def rdm(S,open_,ins={}):
        """open_: list of (x,y); ins: {(x,y): 2x2 operator}. returns rho[ket...,bra...] ordering of open_ as (pairs)
        rho = sum over traced; value = tr(O rho), index order: superindex per site 2*ket+bra."""
        W=S.W; pos={x*W+y:k for k,(x,y) in enumerate(open_)}; I={x*W+y:o for (x,y),o in ins.items()}
        allp=sorted(list(pos)+list(I)); a0=min(allp); a1=max(allp); ops=sorted(pos)
        n=len(ops); cut=ops[n//2-1]+1 if n>1 else a1+1
        A=S.A; L=torch.eye(A[a0%W].shape[1],dtype=S.R.dtype)[None]
        for p in range(a0,cut):
            a=A[p%W]
            if p in pos:
                Xa=[L@a[t] for t in(0,1)]; L=torch.stack([a[s].T@Xa[t] for s in(0,1) for t in(0,1)],1).reshape(-1,a.shape[2],a.shape[2])  # s bra, t ket
            elif p in I: b=torch.einsum('st,tab->sab',I[p].to(a.dtype),a); L=a[0].T@(L@b[0])+a[1].T@(L@b[1])
            else: L=a[0].T@(L@a[0])+a[1].T@(L@a[1])
        R=S.R[None]
        for q in range((a1//W+1)*W-1,cut-1,-1):
            a=A[q%W]
            if q in pos:
                Xa=[a[t]@R for t in(0,1)]; R=torch.stack([Xa[t]@a[s].T for s in(0,1) for t in(0,1)],0).reshape(-1,a.shape[1],a.shape[1])  # ket t left, bra s
            elif q in I: b=torch.einsum('st,tab->sab',I[q].to(a.dtype),a); R=(b[0]@R)@a[0].T+(b[1]@R)@a[1].T
            else: R=(a[0]@R)@a[0].T+(a[1]@R)@a[1].T
        # tr( L^T-type pairing ): value = sum_{bra,ket} L[bra,ket] R[ket,bra]
        M=L.reshape(len(L),-1)@R.transpose(1,2).reshape(len(R),-1).T
        M=M.reshape([4]*n); inv=[ops.index(x*W+y) for x,y in open_]
        return M.permute(inv).double()   # superindex 2*bra+ket for each open site
    def bond(S,p,q,M):
        E=0
        for a in range(3):
            for b in range(3):
                if M[a][b]!=0:
                    E+=float(M[a][b])*S.val({p:SO[a],q:SO[b]})
        return E
    def val(S,ins): return float(S.rdm([],ins)) if False else S._val(ins)
    def _val(S,ins):
        W=S.W; I={x*W+y:o for (x,y),o in ins.items()}; a1=max(I); A=S.A; L=None
        a0=min(I)
        for p in range(a0,(a1//W+1)*W):
            a=A[p%W]; b=torch.einsum('st,tab->sab',I[p],a) if p in I else a
            L=a[0].T@b[0]+a[1].T@b[1] if L is None else a[0].T@(L@b[0])+a[1].T@(L@b[1])
        return float((L*S.R.T).sum())
def bulk(S,rows,M):  # bonds with both ends in given rows, per column
    e=0
    for y in rows:
        e+=S.bond((0,y),(1,y),M['h'])
        if y+1 in rows: e+=S.bond((0,y),(0,y+1),M['v'])+S.bond((0,y+1),(1,y),M['d'])
    return e
