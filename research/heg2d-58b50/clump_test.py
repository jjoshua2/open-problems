# start the round 3 state from the walkers that broke round 4: do they come back to the normal region?
import sys,glob;sys.path.insert(0,'/home/user/rf/claude-refits')
import numpy as np,eg
K='/mnt/project-files/heg2d-58b50/58b50/';F=sorted(glob.glob('/home/user/r58/runs/58b50/f1.bad/b*.npz'));E=np.concatenate([np.load(f)['E'] for f in F]);X=np.load(F[-1])['last'];b=np.flatnonzero(E.mean(0)>-19000)
g=eg.load('58b50')
def geo(X):
    r=[]
    for x in X: p=x.reshape(-1,2);d=p[:,None]-p[None];d-=g.L*np.round(d/g.L);q=np.hypot(*d.transpose(2,0,1))/g.rs;q+=9*np.eye(len(p));r.append((np.sort(q.min(1))[:3].round(2),(q<1).sum()/2))
    return r
x4=X[b].copy();print('closest distances in rs and pairs below 1 rs, bad:',geo(x4[:4]),'good:',geo(X[np.setdiff1d(np.arange(64),b)][:3]))
for cf in ('c3','start'):
    c,eta=eg.coefs(g,'58b50',K+cf+'.npz' if cf!='start' else '/home/user/r58/start.npz');x=np.ascontiguousarray(x4.copy())
    for k in range(int(sys.argv[1])):
        lp,st=g.hmc(x,10,12,.1,900+k);m=g.measure(x);e,_=g.energy(m,c);print(cf,k,'E med %.0f mean %.0f max %.0f'%(np.median(e),e.mean(),e.max()),'2logpsi',lp.mean().round(1),lp.min().round(1),'acc',st[0].round(2),flush=True)
