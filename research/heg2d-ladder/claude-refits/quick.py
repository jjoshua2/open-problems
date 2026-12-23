# finite-difference checks of gradient, Laplacian and backflow derivatives for one cell: python3 quick.py CELL...
import sys,time,numpy as np,eg
for name in sys.argv[1:]:
    g=eg.load(name); c,eta=eg.coefs(g,name); r=np.random.default_rng(1); W=8
    X=eg.start(g,W,2); t=time.time(); lp,st=g.hmc(X,20,8,.03,1); th=time.time()-t
    t=time.time(); m=g.measure(X); tm=time.time()-t; E,l=g.energy(m,c)
    x=X[0]; a=np.array([g.logpsi(z)[0] for z in X]); v,gr=g.grad(x,1.); e=g.rs*1e-4; fd=[]
    for i in (0,5,2*g.n-1): p=x.copy();p[i]+=e;q=x.copy();q[i]-=e; fd.append((gr[i],(g.grad(p,1.)[0]-g.grad(q,1.)[0])/(2*e)))
    Y=m['Y'][0]; N=2*g.n; res=[]; eg.lib.logpsiy.restype=None
    def f(Q): o=np.zeros(len(Q)); eg.lib.logpsiy(len(Q),eg.P(np.ascontiguousarray(Q)),eg.P(o)); return o
    l0=f(Y[None])[0]
    for h in (g.rs*4e-3,g.rs*2e-3): p=f(Y+h*np.eye(N)); q=f(Y-h*np.eye(N)); res.append(((p+q-2*l0).sum()/h**2,(((p-q)/(2*h))**2).sum()))
    R=[(4*res[1][k]-res[0][k])/3 for k in (0,1)]
    print(name,'n',g.n,'ns',g.ns,'L',round(g.L,3),'hmc s/traj/walker',round(th/160*4,4),'acc',st.round(2),'measure s/walker*core',round(tm/8*4,3))
    print('  logpsi features-direct',np.ptp(l-a),'grad',np.round(fd,5).tolist(),'lap',m['l'][0]@c,R[0],'|g|2',np.einsum('ij,i,j',m['G'][0],c,c),R[1],'E',E.round(0)[:4],flush=True)
