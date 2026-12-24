"""energies of psi0 Phi(block sums) for several Phi on the same samples: gvar.py dump..."""
import sys,numpy as np
D=[np.load(f) for f in sys.argv[1:]]; L=int(D[0]['L']); m=max(d['r'].shape[1] for d in D); pad=lambda a:np.concatenate([a,np.zeros((a.shape[0],m-a.shape[1])+a.shape[2:],a.dtype)],1)
U=np.concatenate([d['U'] for d in D]); f0=np.concatenate([d['f0'] for d in D]).astype(float); r=np.concatenate([pad(d['r']) for d in D]).astype(float); fc=np.concatenate([pad(d['fc']) for d in D]); ch=np.concatenate([d['ch'] for d in D]); n,G=f0.shape; mu=f0.mean(0); mu0=(1-float(D[0]['c0'])); print('n',n,'E0',(U-r.sum(1)).mean()/L,'sum mu',mu.sum(),mu0)
def en(phi):
    a=phi(f0-mu); b=U*a-(r*phi(fc-mu)).sum(1); E=(a*b).sum()/(a*a).sum(); base=U-r.sum(1); E0=base.mean(); u=a*a/np.mean(a*a); q=a*b/np.mean(a*a)-E*u-(base-E0); se=np.array([q[ch==c].mean() for c in range(128)]).std(ddof=1)/128**.5; el=b/a; v=(u*(el-E)**2).mean(); return (E-E0)/L,se/L,(a*a).sum()**2/(a**4).sum()/n,v/L
def grp(x,nb): return x.reshape(x.shape[:-1]+(nb,G//nb)).sum(-1)
def lin(s): return lambda x:1+s*x.sum(-1)
def prod(s,nb,k):
    def f(x):
        y=s*grp(x,nb); t=y/np.sqrt(1+(y*y).sum(-1,keepdims=True)/k**2) if k else y; return 1+y.sum(-1)+np.prod(1+t,-1)-1-t.sum(-1)
    return f
def show(nm,p): e=en(p); print(f'{nm:28s} {e[0]*1e5:+7.0f} ({e[1]*1e5:.0f})  ess {e[2]:.2f} var/L {e[3]:.4f}',flush=True)
for s in (1,1.2): show(f'linear s={s}',lin(s))
for nb in [b for b in (2,3,4,6,8,12,16,24) if G%b==0]:
    for k in (1,2,0):
        for s in (1,1.3): show(f'blocks {nb} damp {k} s={s}',prod(s,nb,k))
