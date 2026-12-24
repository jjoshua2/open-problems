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
F=(f0-mu).sum(1); print('F2',(F*F).mean(),'median |F|',np.median(abs(F)),'sum Fb2',[(b,(grp(f0-mu,b)**2).sum(1).mean()) for b in (2,6,12,24)])
def quad(s,nb,k,w=.5):
    def f(x):
        y=s*grp(x,nb); F=y.sum(-1); S=(y*y).sum(-1); return 1+F+w*(F*F-S)/(1+(F*F+S)/k**2)
    return f
def expo(s,nb,k,p=2):          # (1+F) exp(-bounded)
    def f(x):
        y=s*grp(x,nb); F=y.sum(-1); t=y/(1+(y*y).sum(-1,keepdims=True)/k**2)**.5; return (1+F)*np.exp(np.log1p(np.clip(t,-.9,9)).sum(-1)-np.log1p(np.clip(t.sum(-1),-.9,9)))
    return f
def en2(p,ref):
    A=p(f0-mu);B=U*A-(r*p(fc-mu)).sum(1);C=ref(f0-mu);Dd=U*C-(r*ref(fc-mu)).sum(1); g=lambda i:(A[i]*B[i]).sum()/(A[i]**2).sum()-(C[i]*Dd[i]).sum()/(C[i]**2).sum(); d=g(slice(None)); cs=np.array([g(ch%16!=c) for c in range(16)]); return d/L,np.sqrt(15/16*((cs-cs.mean())**2).sum())/L
def cmp(nm,p): d=en2(p,lin(1)); print(f'{nm:28s} vs linear {d[0]*1e5:+7.1f} ({d[1]*1e5:.1f})',flush=True)
cmp('lin .9',lin(.9))
for nb in (6,12,24):
    for k in (.5,1): cmp(f'prod {nb} {k}',prod(1,nb,k))
    for k in (.5,1,2):
        cmp(f'quad {nb} {k}',quad(1,nb,k)); cmp(f'quad w=.3 {nb} {k}',quad(1,nb,k,.3))
    for k in (.5,1): cmp(f'expo {nb} {k}',expo(1,nb,k))
