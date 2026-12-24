# python crowd.py PARAMFILE NU:ND RS NL EPS : chains started from crowded configurations must relax to the same energy as ordinary ones
import numpy as np,sys,export,heg,time
def crowded(g,W,seed):
    r=np.random.default_rng(seed); X=[]
    for k in range(W):
        f=r.uniform(size=(g.n,3)); m=k%4
        if m<3: f=.5+(.35,.55,.75)[m]*(f-.5)                       # everything squeezed towards a point
        else: q=r.random(g.n)<.5; f[q]=.5+.3*(f[q]-.5)             # half of the electrons in a clump
        X.append((f@g.A).ravel())
    return np.array(X)
def run(f,n,rs,nl,eps,W=128,seed=7,rounds=60,log=True):
    g,th,_=export.load(f,n,rs); g.set(th); X=crowded(g,W,seed); lo=[]
    for k in range(400): lp,a=g.hmc(X,1,nl,eps*(.02,.05,.12,.3)[min(k//100,3)],seed*1000+k); g.kick(X,seed*1000+500+k)
    for k in range(40): g.hmc(X,2,nl,eps,seed*1000+2000+k); g.kick(X,seed*1000+3000+k)
    E=[]; L=[]
    for k in range(rounds): g.hmc(X,2,nl,eps,seed*1000+4000+k); g.kick(X,seed*1000+5000+k); m=g.measure(X); E.append(m['E']); L.append(m['lp'])
    E=np.array(E).mean(0); L=np.array(L).mean(0); md=np.median(L); mad=np.median(abs(L-md))*1.48; bad=(L>md+8*mad)|(abs(E-np.median(E))>10*1.48*np.median(abs(E-np.median(E)))); by=[int(bad[i::4].sum()) for i in range(4)]
    if log: print(f'crowded starts: trapped {int(bad.sum())} of {W} (by kind {by}) lp max {L.max():.1f} median {md:.1f}; E of the rest {E[~bad].mean():.2f} +- {E[~bad].std()/max(1,(~bad).sum())**.5:.2f}',flush=True)
    return int(bad.sum())
if __name__=='__main__': t=time.time(); run(sys.argv[1],tuple(int(v) for v in sys.argv[2].split(':')),float(sys.argv[3]),int(sys.argv[4]),float(sys.argv[5])); print(f'{time.time()-t:.0f}s')
