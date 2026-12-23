import sys,numpy as np,eg
name,cf=sys.argv[1:3]; g=eg.load(name); c,eta=eg.coefs(g,name,cf); X=eg.start(g,48,5); g.hmc(X,40,10,.03,1); g.hmc(X,60,12,.1,2); T=c[eg.NL:]; w=[]
n,L,rs=g.n,g.L,g.rs; ab=4*np.pi**2*(n/26)*np.array([.65,1,1.6,2.5,4,6.5]); ij=[(a,b) for a in range(12) for b in range(a,12)]; nu=n//g.ns; same=(np.arange(n)<nu)[:,None]==(np.arange(n)<nu)[None]
def wi(x):
    d=x.reshape(n,2)/L; d=d[:,None]-d[None]; d-=np.round(d); e=d-np.where(d>0,1.,-1.); V=np.zeros((12,n,2))
    for b in range(6):
        f,h=np.exp(-ab[b]*d*d),np.exp(-ab[b]*e*e); A=d*f+e*h; B=f+h; v=L/rs*A*B[...,::-1]
        for a in range(2):
            k=0+(same if g.ns==1 else same); 
        V[2*b]=(v*same[...,None]).sum(1); V[2*b+1]=(v*(~same)[...,None]).sum(1)
    U=V/np.sqrt(1+(V**2).sum(-1,keepdims=True)/4); return sum(t*(U[a]*U[b]).sum(-1) for t,(a,b) in zip(T,ij))
for k in range(6): g.hmc(X,4,12,.1,10+k); w+=[wi(x) for x in X]
w=np.array(w); m=g.measure(X); print(name,'check',np.ptp(m['h'][:,eg.NL:]@T-np.array([wi(x).sum() for x in X])),'w_i quantiles .001 .01 .5 .99 .999 max',np.quantile(w,[.001,.01,.5,.99,.999,1]).round(2))
