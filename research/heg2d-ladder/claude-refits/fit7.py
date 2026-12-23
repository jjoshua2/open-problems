# python3 fit7.py CELL OUT SAMPLED_COEF|pack DIR... : linear method over the amplitude and all backflow coefficients.
# The step is chosen by evaluating the changed states exactly on held-out walkers (correlated sampling),
# because first derivatives alone mislead when changes of the backflow and of the amplitude cancel. BF=0: polynomial backflow only.
import sys, os, time, numpy as np, eg
from ana import load, groups, rew
from scipy.linalg import eig
def main(cell,out,cf,dirs):
    g=eg.load(cell); c0,eta0=eg.coefs(g,cell,cf); A=load(dirs); gi=groups(A['w']); N=len(gi); G=A['G']; Gf=G.reshape(-1,eg.NF); mv=lambda v:(Gf@v).reshape(N,eg.NF); u=1e6/g.n
    bf0=g.bf.copy(); Gc0=mv(c0); E0=u*(A['V']-.5*(A['l']@c0+Gc0@c0)); l0=A['h']@c0
    m=rew(A,E0,0*l0,gi); print(f'sampled state {m[0]:.2f} +- {m[1]:.2f} sd {E0.std():.1f} n {N}',flush=True)
    NT=int(os.environ.get('NTEST','5120')); half=[np.flatnonzero(gi%2==0),np.flatnonzero(gi%2==1)]
    ij=[(a,b) for a in range(12) for b in range(a,12)]; lin=[33,35]+list(range(37,eg.NL))+list(range(1,33)); tri=list(range(eg.NL,eg.NF))
    if g.ns==1: lin=[f for f in lin if not (9<=f<17 or 25<=f<33)]; tri=[eg.NL+k for k,(a,b) in enumerate(ij) if a%2==0 and b%2==0]
    free=np.array(lin+tri); mk=g.mask(); mk[16:]*=int(os.environ.get('BF','1')); xe=[k for k in np.flatnonzero(mk) if A['oe'][:,k].std()>0]; nf=len(free); ne=len(xe); n=nf+ne
    c=c0.copy(); c[34]=0; Gc=Gc0+G[:,:,34]*(c[34]-c0[34]); E=u*(A['V']-.5*(A['l']@c+Gc@c)); l=A['h']@c; w=np.exp(2*(l-l0)-np.max(2*(l-l0)))   # the displacement cost stays at zero
    O=np.c_[A['h'][:,free],A['oe'][:,xe]]; dE=np.c_[-.5*u*(A['l'][:,free]+2*Gc[:,free]),A['dEe'][:,xe]]; RID=np.zeros(n); RID[:nf][free>=eg.NL]=2e-2*(50/g.rs)
    def solve(s,shifts):
        W=w[s]/w[s].sum(); o=O[s]-W@O[s]; sc=np.sqrt(W@o**2)+1e-300; o=o/sc; d=dE[s]/sc; e=E[s]-W@E[s]; S=np.eye(n+1); oW=o*W[:,None]; S[1:,1:]=oW.T@o; H=np.zeros((n+1,n+1)); f=oW.T@e; H[1:,0]=f; H[0,1:]=f+W@d; H[1:,1:]=(oW*e[:,None]).T@o+oW.T@d; r=[]
        for sh in shifts:
            Hs=H.copy(); Hs[1:,1:]+=sh*u*np.eye(n)+np.diag(RID/(sc**2+1e-20)); ev,vec=eig(Hs,S+np.diag(np.r_[0,1e-8*np.ones(n)])); ok=(np.abs(ev.imag)<1e-6*np.abs(ev.real)+1e-9)&(np.abs(vec[0])>.05*np.linalg.norm(vec,axis=0))
            if not ok.any(): r.append(None); continue
            k=np.argmin(np.where(ok,ev.real,1e99)); v=vec[:,k].real; r.append(v[1:]/v[0]/sc)
        return r
    def new(dc):
        c1=c.copy(); c1[free]+=dc[:nf]; ex=np.zeros(eg.NB); ex[xe]=dc[nf:]; return c1,(np.r_[eta0[0],eta0[1]]+ex[:16]*np.tile(eg.etascale(g),2)).reshape(2,8),None,bf0+ex[16:]
    te=half[1]; te=te[np.linspace(0,len(te)-1,min(NT,len(te))).astype(int)]; X=np.ascontiguousarray(A['X'][te].astype(float)); gt=np.unique(gi[te],return_inverse=True)[1]
    CT=g.ct; eg.setcoef(g,c0,eta0,None,bf0,CT); m0=g.measure(X); e0,k0=g.energy(m0,c0); r0=rew(A,e0,0*k0,gt)
    def exact(p):
        eg.setcoef(g,*p,ct=CT); m=g.measure(X); e,k=g.energy(m,p[0]); q=rew(A,e,k-k0,gt); dj=q[3]-r0[3]; K=len(dj); return q[0]-r0[0],((K-1)/K*((dj-dj.mean())**2).sum())**.5,q[2]
    SH=[float(x) for x in os.environ.get('SH','1e-1,1e-2,3e-3,1e-3,3e-4,1e-4,1e-5').split(',')]; D=solve(half[0],SH); best=None
    for sh,d in zip(SH,D):
        if d is None: continue
        for a in (1.,):
            t=time.time(); r=exact(new(a*d)); print(f'shift {sh:.0e} step {a} held-out gain {r[0]:+.2f} +- {r[1]:.2f} ESS {r[2]:.2f}  {time.time()-t:.0f}s',flush=True)
            if r[2]>.3 and (best is None or r[0]<best[0]): best=(r[0],r[1],r[2],sh,a)
    d=solve(half[0],[best[3]])[0]; r=exact(new(.5*d)); print(f'shift {best[3]:.0e} step 0.5 held-out gain {r[0]:+.2f} +- {r[1]:.2f}')
    if r[0]<best[0]: best=(r[0],r[1],r[2],best[3],.5)
    p=new(best[4]*solve(np.arange(N),[best[3]])[0]); print(f'chosen shift {best[3]:.0e} step {best[4]} held-out gain {best[0]:+.2f} +- {best[1]:.2f} ESS {best[2]:.2f}')
    np.savez(out,ct=g.ct,c=p[0],eta=p[1],bf=p[3]); print('saved',out,np.round(p[0][33:eg.NL],2).tolist(),'tri',np.abs(p[0][eg.NL:]).max().round(3),'eta0',(p[1]/eg.etascale(g))[:,0].round(4),'plane waves',p[3][:16].round(4).tolist(),'bounded',p[3][16:].round(3).tolist())
main(sys.argv[1],sys.argv[2],sys.argv[3],sys.argv[4:])
