import glob,sys,numpy as np
from scipy.optimize import minimize
fs=sorted(glob.glob(sys.argv[1])); Z=[np.load(f) for f in fs]; m=max(z['r'].shape[1] for z in Z); pad=lambda a: np.pad(a,((0,0),(0,m-a.shape[1])))
r=np.concatenate([pad(z['r']) for z in Z]).astype(float); an=np.concatenate([pad(z['an']) for z in Z]).astype(float); a0=np.concatenate([z['a0'] for z in Z]); U=np.concatenate([z['U'] for z in Z]); c0=float(Z[0]['c0']); n=len(a0); L=int(sys.argv[2])
# mean normalised: F = a/m - 1 
md=np.median(a0); F0=a0/md-1; Fn=an/md-1; print('n',n,'c0',c0,'F quantiles',np.quantile(F0,[.01,.1,.25,.5,.75,.9,.99]).round(3))
G={'one':(lambda F,p:np.ones_like(F),[]),'lin':(lambda F,p:1+p[0]*F,[1.]),'exp':(lambda F,p:1+p[0]*F+.5*(p[0]*F)**2/(1+(p[1]*F)**2),[1.,.5]),'exp2':(lambda F,p:1+p[0]*F+p[2]*F**2/(1+(p[1]*F)**2),[1.,.5,.5]),'exp3':(lambda F,p:1+p[0]*F+(p[2]*F**2+p[3]*F**3)/(1+(p[1]*F)**2),[1.,.5,.5,0.])}
def en(g,p,idx):
    g0=g(F0[idx],p); gn=g(Fn[idx],p); num=g0*(U[idx]*g0-(r[idx]*gn).sum(1)); return num,g0*g0
def E(g,p,idx): a,b=en(g,p,idx); return a.sum()/b.sum()/L
idx=np.arange(n); ref=None
for k,(g,p0) in G.items():
    # 4-fold cross-validation by blocks of chains (row index mod 128 = chain)
    ch=idx%128//32; num=np.zeros(n); den=np.zeros(n)
    for q in range(4):
        tr,te=idx[ch!=q],idx[ch==q]; p=minimize(lambda p:E(g,p,tr),p0,method='Nelder-Mead',options=dict(xatol=1e-3,fatol=1e-8,maxiter=400)).x if len(p0) else []
        num[te],den[te]=en(g,p,te)
    e=num.sum()/den.sum(); d=(num-e*den)/den.mean(); 
    if k=='lin': ref=(num,den,e)
    s=''
    if ref is not None: d2=(num-e*den)/den.mean()-(ref[0]-ref[2]*ref[1])/ref[1].mean(); s=f'vs lin {(e-ref[2])/L:+.5f} +- {d2.std()/np.sqrt(n)/L:.5f}'
    print(k,f'{e/L:.5f} +- {d.std()/np.sqrt(n)/L:.5f}',s,'ess',round(den.sum()**2/(den**2).sum()/n,3),np.round(p,3))
