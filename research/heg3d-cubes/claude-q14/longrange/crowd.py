# python crowd.py PARAMFILE N RS NL EPS [CAP] [WALKERS] : chains started from crowded or spin-separated configurations must relax to ordinary ones.
# Adapted from the Q-15 task's crowd.py; kinds 4 and 5 (spin layers, spin blobs) are new.
import numpy as np,sys,export,heg,time
def crowded(g,W,seed):
    r=np.random.default_rng(seed); X=[]; m0=g.n//2; up=np.arange(g.n)<m0
    for k in range(W):
        f=r.uniform(size=(g.n,3)); m=k%6
        if m<3: f=.5+(.35,.55,.75)[m]*(f-.5)               # everything squeezed towards a point
        elif m==3: q=r.random(g.n)<.5; f[q]=.5+.3*(f[q]-.5) # half of the electrons in a clump
        elif m==4: p=1+(k//6)%2; f[:,0]=(np.where(up,0.,.5)+.5*f[:,0]+r.integers(0,p,g.n))/p # up and down spins in separate layers
        else: f[~up]=.5+.45*(f[~up]-.5)                     # one spin squeezed
        X.append((f*g.L).ravel())
    return np.array(X)
def run(g,nl,eps,W=126,seed=7,rounds=40):
    X=crowded(g,W,seed)
    for k in range(300): g.hmc(X,1,nl,eps*(.02,.05,.12,.3)[min(k//75,3)],seed*1000+k); g.kick(X,seed*1000+500+k)
    for k in range(40): g.hmc(X,2,nl,eps,seed*1000+2000+k); g.kick(X,seed*1000+3000+k)
    Y=heg.warm(g,g.start(W,seed+1),nl,eps,seed+1,verbose=False); E=[];L=[];E0=[];L0=[]
    for k in range(rounds):
        for Z,e,l,s in ((X,E,L,0),(Y,E0,L0,1)): g.hmc(Z,2,nl,eps,seed*1000+4000+500*s+k); g.kick(Z,seed*1000+6000+500*s+k); m=g.measure(Z); e.append(m['E']); l.append(m['lp'])
    E,L,E0,L0=[np.array(v).mean(0) for v in (E,L,E0,L0)]; md=np.median(L0); mad=np.median(abs(L0-md))*1.48; me=np.median(E0); ma=np.median(abs(E0-me))*1.48; bad=(abs(L-md)>7*mad)|(abs(E-me)>10*ma); ok=~bad; se=lambda a:a.std()/max(1,len(a))**.5
    print(f'crowded starts: trapped {bad.sum()} of {W} by kind {[int(bad[i::6].sum()) for i in range(6)]} | lp crowded max {L.max():.1f} median {np.median(L):.1f}, ordinary {md:.1f} | E of the rest {E[ok].mean():.1f} +- {se(E[ok]):.1f}, ordinary {E0.mean():.1f} +- {se(E0):.1f}',flush=True); return int(bad.sum())
if __name__=='__main__':
    a=sys.argv; n,rs=int(a[2]),float(a[3]); t=time.time(); z=np.load(a[1]); cap=float(a[6]) if len(a)>6 else 2.; g=heg.Gas(n,rs,cap=cap); th=z['avg']
    if len(th)!=g.B.shape[1]: g.noslope()
    c=g.set(th); T=np.zeros((8,8)); T[heg.IU]=c[g.sl['T']]; T=T+np.triu(T,1).T; print('T eigenvalues * Lc^2',(np.linalg.eigvalsh(T)*g.Lc**2).round(1)); sys.exit(run(g,int(a[4]),float(a[5]),*([int(a[7])] if len(a)>7 else [])) and 3)
