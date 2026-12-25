"""Dense 2D gas without the coordinate map: pair + shell + three-electron + backflow state on the N-07 kernels.
python3 dense.py CELL OUTDIR [rounds] [walkers] [blocks] : direct sampling and linear-method refit, repeated."""
import sys, os, time, json, re, numpy as np, eg
from scipy.linalg import eig
P=eg.P; d=eg.d; lib=eg.lib
ZERO=np.zeros((2,6))
LIN=list(range(1,33)); TRI=list(range(eg.NL,eg.NF)); XE=list(range(eg.NB))
PLAIN=os.environ.get('PLAIN')=='1'   # pair, shells and polynomial backflow only
FREE=np.array(LIN if PLAIN else LIN+TRI); NBF=16 if PLAIN else eg.NB
def gas(cell):
    n,ns,rs=eg.cell(cell); L=rs*np.sqrt(np.pi*n); z=np.zeros(8)
    return eg.Gas(rs,dict(cutoff=L/2,u_par=z,u_anti=z,eta_par=z,eta_anti=z,p=z,ps=z,w=0.),n,ns)
def start(g):
    c=np.zeros(eg.NF); c[0]=1; return dict(c=c,eta=np.zeros((2,8)),bf=np.zeros(28))
def use(g,s): eg.setcoef(g,s['c'],s['eta'],ZERO,s['bf'])
def warm(g,s,W,seed,eps,nl):
    use(g,s); X=eg.start(g,W,seed)
    if seed%2: X=np.random.default_rng(seed).uniform(0,g.L,X.shape)
    old=np.full(W,np.nan); K=8 if g.n<60 else 12
    for k in range(K):   # a start next to a node can freeze: replace frozen or very unlikely walkers by copies of others, during warm-up only
        lp,st=g.hmc(X,10,nl,eps*(.3 if k<2 else 1),seed*1000+k)
        if 2<=k<K-2: bad=(lp<np.median(lp)-60)|(lp==old); ok=np.flatnonzero(~bad); X[bad]=X[np.random.default_rng(seed+k).choice(ok,bad.sum())]
        old=lp
    return X
def sample(g,s,X,blocks,seed,eps,nl,nt,deriv=True):
    use(g,s); c=s['c']; A={k:[] for k in 'EVKOD'}; acc=0; u=1e6/g.n; A['X']=[]; A['G']=[]
    for b in range(blocks):
        lp,st=g.hmc(X,nt,nl,eps,seed*100000+b); acc+=st[0]/blocks
        m=g.measure(X,c if deriv else None,(np.arange(eg.NB)<NBF).astype(np.int32)); Gc=np.einsum('wij,j->wi',m['G'],c); lap=m['l']@c; gg=Gc@c
        A['E'].append(u*(m['V']-.5*(lap+gg))); A['V'].append(u*m['V']); A['K'].append(u*np.stack([-.5*(lap+gg),.5*gg],1)); A['X'].append(X.copy())
        if deriv: A['O'].append(np.c_[m['h'][:,FREE],m['oe'][:,:NBF]]); A['D'].append(np.c_[-.5*u*(m['l'][:,FREE]+2*Gc[:,FREE]),m['dEe'][:,:NBF]])
    A={k:np.array(v) for k,v in A.items() if len(v)}; fr=(A['X'][1:]==A['X'][:-1]).all(-1).mean(0)>.9   # walkers that never moved carry no information
    if fr.any(): print('   dropped frozen walkers',fr.sum(),flush=True)
    return {k:v[:,~fr] for k,v in A.items()},acc
def solve(E,O,D,shifts,ridge):
    O=O@TB; D=D@TB; n=O.shape[1]; o=O-O.mean(0); sc=o.std(0)+1e-300; o=o/sc; D=D/sc; e=E-E.mean(); N=len(E); S=np.eye(n+1); S[1:,1:]=o.T@o/N
    H=np.zeros((n+1,n+1)); f=o.T@e/N; H[1:,0]=f; H[0,1:]=f+D.mean(0); H[1:,1:]=(o*e[:,None]).T@o/N+o.T@D/N; r=[]
    for sh in shifts:
        Hs=H.copy(); Hs[1:,1:]+=sh*np.eye(n); ev,v=eig(Hs,S+np.diag(np.r_[0,ridge*np.ones(n)])); ok=(abs(ev.imag)<1e-6*abs(ev.real)+1e-6)&(abs(v[0])>.05*np.linalg.norm(v,axis=0))
        if not ok.any(): r.append(None); continue
        k=np.argmin(np.where(ok,ev.real,1e99)); w=v[:,k].real; r.append(TB@(w[1:]/w[0]/sc))
    return r
def smooth_basis():
    """Orthonormal combinations of the radial polynomials (pair and backflow). The raw powers are so nearly parallel that the ridge in the solver blocks real improvements."""
    x=(np.arange(2000)+.5)/2000; q=(x-1)**3; dq=3*(x-1)**2; n=len(FREE)+NBF; T=np.eye(n)
    def ortho(f,df,w):
        M=(f*w)@f.T+.05*(df*w)@df.T; sc=np.diag(M)**-.5; e,v=np.linalg.eigh(M*sc[:,None]*sc); k=e>1e-13*e[-1]; return (sc[:,None]*v)*np.where(k,np.where(k,e,1)**-.5,0)
    pol=[(1+3*x,3+0*x)]+[(x**l,l*x**(l-1)) for l in range(2,9)]; B=ortho(np.array([q*a for a,b in pol]),np.array([dq*a+q*b for a,b in pol]),x)
    pe=[(x**l,l*x**max(l-1,0)) for l in range(8)]; C=ortho(np.array([q*a for a,b in pe]),np.array([dq*a+q*b for a,b in pe]),x**3)
    m=len(FREE); T[0:8,0:8]=B; T[8:16,8:16]=B; T[m:m+8,m:m+8]=C; T[m+8:m+16,m+8:m+16]=C; return T
TB=smooth_basis()
def moved(g,s,dp):
    c=s['c'].copy(); c[FREE]+=dp[:len(FREE)]; x=np.zeros(eg.NB); x[:NBF]=dp[len(FREE):]
    return dict(c=c,eta=s['eta']+x[:16].reshape(2,8)*eg.etascale(g),bf=s['bf']+x[16:])
def corr(g,s0,s1,X):
    """energy change s1-s0 on samples of s0, exact, with blocks by walker (X: blocks, walkers, 2n)"""
    B,W=X.shape[:2]; x=np.ascontiguousarray(X.reshape(B*W,-1)); r=[]
    for s in (s0,s1): use(g,s); m=g.measure(x); r.append(g.energy(m,s['c']))
    w=np.exp(2*(r[1][1]-r[0][1]-(r[1][1]-r[0][1]).max())).reshape(B,W); e0=r[0][0].reshape(B,W); e1=r[1][0].reshape(B,W); ess=w.sum()**2/(w*w).sum()/w.size
    f=lambda k:(w[:,k]*e1[:,k]).sum()/w[:,k].sum()-e0[:,k].mean()
    J=np.array([f(np.arange(W)%32!=j) for j in range(32)]); return f(np.arange(W)),((J-J.mean())**2).sum()**.5*(31/32)**.5,ess
def stat(a): # blocks, walkers
    return a.mean(),a.mean(0).std(ddof=1)/a.shape[1]**.5,a.std()
if __name__=='__main__':
    cell,out=sys.argv[1:3]; R=int(sys.argv[3]); W=int(sys.argv[4]); B=int(sys.argv[5]); g=gas(cell); os.makedirs(out,exist_ok=True); eps=float(os.environ.get('EPS','.15')); nl=8; nt=int(os.environ.get('NT','2'))
    st=os.environ.get('START'); s=dict(np.load(st)) if st else start(g)
    for r in range(R):
        t=time.time(); X=warm(g,s,W,r+int(os.environ.get('SEED','10')),eps,nl); A,acc=sample(g,s,X,B,r+1,eps,nl,nt); E=A['E']; m=stat(E); a=E-E.mean(); ac=(a[1:]*a[:-1]).mean()/(a*a).mean()
        print(f'{cell} round {r} E {m[0]:.1f} +- {m[1]:.1f} sd {m[2]:.0f} acc {acc:.2f} ac {ac:.2f} {time.time()-t:.0f}s',flush=True)
        W=E.shape[1]; O=A['O']; D=A['D']; ev=np.arange(W)%2==0; fl=lambda q:q.reshape(-1,*q.shape[2:]); sh=[m[2]*z for z in (3.,.3,.03,.003)]
        te=A['X'][::max(1,B*W//2//4000)][:,~ev]; best=None
        for z,dp in zip(sh,solve(fl(E[:,ev]),fl(O[:,ev]),fl(D[:,ev]),sh,1e-7)):
            if dp is None or not np.isfinite(dp).all(): continue
            q=corr(g,s,moved(g,s,dp),te); print(f'   shift {z:.1e} gain {q[0]:.1f} +- {q[1]:.1f} ess {q[2]:.2f}',flush=True)
            if q[2]>.3 and (best is None or q[0]<best[0]): best=(q[0],z)
        if best is None or best[0]>0: print('no gain'); break
        s=moved(g,s,solve(fl(E),fl(O),fl(D),[best[1]],1e-7)[0]); np.savez(f'{out}/c{r+1}.npz',**s)
        print(f'   took {time.time()-t:.0f}s',flush=True)
