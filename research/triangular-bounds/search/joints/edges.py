"""Tensors of a strip state and its two edges as seen by the gates, for the searches in this folder (torch, not part of any proof).

Operator words are built from 1, X, Z, J = iY, so everything is real.  Cell: a strip state in exact gauge.  Edge3: the transfer matrix of one column with operators on
the three outer rows, projected on the few environments that matter (balanced truncation: random words from both sides, then a singular value decomposition)."""
import sys,os,time,math,pickle
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
import numpy as np, torch
from strip import OPS,rot,Model,Strip,optimise
torch.set_num_threads(int(os.environ.get('TH','2'))); D64=torch.float64
PS=[torch.tensor(p,dtype=D64) for p in (np.eye(2),np.array([[0,1.],[1,0]]),np.diag([1.,-1]),np.array([[0,1.],[-1,0]]))]        # 1, X, Z, J
SO=[torch.tensor(o,dtype=D64) for o in OPS]     # Sx, Sz, i Sy
Mh,Mv,Md=[torch.tensor(np.asarray(rot(s),float)) for s in (1,-1,-1)]        # bond matrices of S.S' along a row, along a column, along the diagonal
class Cell:
    """exact-gauge tensors of a uniform strip state: a[y] left isometric, right densities R[y] after row y, ar[y] right isometric"""
    def __init__(S,AL,C,iters=2000):
        S.W=len(AL); S.a=[]
        for a in AL:
            a=np.asarray(a,float); l,r=a.shape[1:]; q=np.linalg.qr(a.reshape(2*l,r))[0]; g=np.sign((q*a.reshape(2*l,r)).sum(0)); S.a.append(torch.tensor((q*g).reshape(2,l,r)))
        C=torch.tensor(np.asarray(C,float)); R=C@C.T; R/=R.trace()
        for k in range(iters):
            N=R
            for a in reversed(S.a): N=a[0]@N@a[0].T+a[1]@N@a[1].T
            N=(N+N.T)/2; N/=N.trace(); d=(N-R).norm(); R=N
            if d<1e-13: break
        S.R=[None]*S.W; S.R[-1]=R
        for y in reversed(range(1,S.W)): a=S.a[y]; R=a[0]@R@a[0].T+a[1]@R@a[1].T; S.R[y-1]=(R+R.T)/2
        S.g=[]; gi=[]
        for R in S.R: e,u=torch.linalg.eigh(R); e=e.clamp_min(1e-15); S.g.append((u*e.sqrt())@u.T); gi.append((u/e.sqrt())@u.T)
        S.ar=[gi[y-1]@S.a[y]@S.g[y] for y in range(S.W)]
def powm(R,p): e,u=torch.linalg.eigh(R); return (u*e.clamp_min(1e-15)**p)@u.T
def two(c,p,q,O,Q):
    """plain two-spin expectation value in a strip"""
    W=c.W; i,j=p[0]*W+p[1],q[0]*W+q[1]
    if i>j: i,j,O,Q=j,i,Q,O
    L=None
    for k in range(i,(j//W+1)*W):
        a=c.a[k%W]; o=O if k==i else Q if k==j else None; b=a if o is None else torch.einsum('st,tab->sab',o,a)
        L=a[0].T@b[0]+a[1].T@b[1] if L is None else a[0].T@(L@b[0])+a[1].T@(L@b[1])
    return float((L*c.R[-1].T).sum())
class Edge3:
    def __init__(S,cell,side,N=400,ncol=12,amp=.3,ampr=.15,tol=1e-7,kmax=80,seed=0,dt=D64):
        W=cell.W; S.side=side; rows=[a for a in cell.a] if side=='top' else [cell.ar[y].transpose(1,2) for y in reversed(range(W))]; S.rows=rows; rho=cell.R[-1]; S.W=W
        q=powm(rho,.25); qi=powm(rho,-.25); S.q,S.qi=q,qi; gen=torch.Generator().manual_seed(seed); rnd=lambda *z:torch.randn(*z,dtype=D64,generator=gen); D=len(rho); v=q@q
        L=v[None].expand(N,D,D).clone(); R=L.clone(); PT=torch.stack(PS)
        def ins(L,a,z):       # L (N,m,D,D), z (N,m',m,4): sum over the operator word
            t=torch.stack([a[i].T@(L@a[j]) for i in (0,1) for j in (0,1)],2); return torch.einsum('nsmp,pi,nmiab->nsab',z,PT.reshape(4,4),t)
        for x in range(ncol):
            zr=ampr*rnd(N,4); zr[:,0]=1; z2=amp*rnd(N,4,4,4); z2[:,:,0,0]=torch.eye(4,dtype=D64)[0]; z2[:,1:]*=.6
            # left words: operators z (r) x z2 (b,e), summed; done row by row with the open index of the later rows kept
            L=qi@L@qi
            for a in rows[:-3]: L=a[0].T@L@a[0]+a[1].T@L@a[1]
            c=torch.einsum('nr,nrbe->nebr',zr,z2)        # total weight tensor (n; e, b, r)
            a=rows[-3]; t=torch.stack([a[i].T@(L@a[j]) for i in (0,1) for j in (0,1)],1); t=torch.einsum('pi,niab->npab',PT.reshape(4,4),t)      # (n, p_r)
            a=rows[-2]; t=torch.stack([a[i].T@(t@a[j]) for i in (0,1) for j in (0,1)],2); t=torch.einsum('nebr,bi,nriac->neac',c,PT.reshape(4,4),t)   # (n, p_e)
            a=rows[-1]; t=torch.stack([a[i].T@(t@a[j]) for i in (0,1) for j in (0,1)],2); L=torch.einsum('ei,neiac->nac',PT.reshape(4,4),t); L=q@L@q
            zr=ampr*rnd(N,4); zr[:,0]=1; z2=amp*rnd(N,4,4,4); z2[:,:,0,0]=torch.eye(4,dtype=D64)[0]; z2[:,1:]*=.6; c=torch.einsum('nr,nrbe->nebr',zr,z2)
            R=q@R@q; a=rows[-1]; t=torch.stack([a[i]@(R@a[j].T) for i in (0,1) for j in (0,1)],1); t=torch.einsum('pi,niab->npab',PT.reshape(4,4),t)     # (n,p_e)
            a=rows[-2]; t=torch.stack([a[i]@(t@a[j].T) for i in (0,1) for j in (0,1)],2); t=torch.einsum('nebr,bi,neiac->nrac',c,PT.reshape(4,4),t)
            a=rows[-3]; t=torch.stack([a[i]@(t@a[j].T) for i in (0,1) for j in (0,1)],2); R=torch.einsum('ri,nriac->nac',PT.reshape(4,4),t)
            for a in reversed(rows[:-3]): R=a[0]@R@a[0].T+a[1]@R@a[1].T
            R=qi@R@qi
        L=torch.cat([v[None]*math.sqrt(N),L]).reshape(N+1,-1)/math.sqrt(N); R=torch.cat([v[None]*math.sqrt(N),R]).reshape(N+1,-1)/math.sqrt(N)
        u,s,vh=torch.linalg.svd(L@R.T); k=min(kmax,int((s>tol*s[0]).sum())); S.sv=s; P=(R.T@vh[:k].T)/s[:k].sqrt(); Q=(u[:,:k]/s[:k].sqrt()).T@L; S.n=k
        im=S.step(Q.reshape(k,D,D)); S.E=torch.einsum('krbeac,acl->rbekl',im,P.reshape(D,D,k)).contiguous(); S.l=v.reshape(-1)@P; S.r=Q@v.reshape(-1)
        S.Lq=qi@Q.reshape(k,D,D)@qi; S.Rp=q@P.T.reshape(k,D,D)@q; S.err=float(abs(S.l@S.r-1)),float((S.l@S.E[0,0,0]-S.l).norm()),float((S.E[0,0,0]@S.r-S.r).norm())
    def step(S,V):      # (n,D,D) -> (n,4,4,4,D,D): operators on rows r, b, e
        L=S.qi@V@S.qi
        for a in S.rows[:-3]: L=a[0].T@L@a[0]+a[1].T@L@a[1]
        for a in S.rows[-3:]:
            t=[[a[i].T@(L@a[j]) for j in (0,1)] for i in (0,1)]; L=torch.stack([sum(float(P[i,j])*t[i][j] for i in (0,1) for j in (0,1) if P[i,j]!=0) for P in PS],-3)
        return S.q@L@S.q
    def cut(S,n):
        import copy; T=copy.copy(S); n=min(n,S.n); T.E=S.E[...,:n,:n].contiguous(); T.l,T.r=S.l[:n],S.r[:n]; T.Lq,T.Rp=S.Lq[:n],S.Rp[:n]; T.n=n; return T
