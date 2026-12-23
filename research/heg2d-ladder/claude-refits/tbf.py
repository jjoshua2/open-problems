# checks of the extended backflow with random coefficients: python3 tbf.py CELL
import sys,time,numpy as np,eg
name=sys.argv[1]; CT=float(sys.argv[2]); g=eg.load(name); c,eta=eg.coefs(g,name); r=np.random.default_rng(3); bf=np.r_[.002*r.normal(size=16)*16/g.n**.5,.05*r.normal(size=12)]; 
if g.ns==1: bf[8:16]=0; bf[17::2]=0
c[eg.NL:]=.2*r.normal(size=78); 
if g.ns==1: ij=[(a,b) for a in range(12) for b in range(a,12)]; c[eg.NL:]*=[a%2==0 and b%2==0 for a,b in ij]
eg.setcoef(g,c,eta,None,bf,CT); X=eg.start(g,8,2); g.hmc(X,20,8,.05,1); t=time.time(); m=g.measure(X,c); print('measure with derivatives, core-s per walker',(time.time()-t)*4/8); E,l=g.energy(m,c); a=np.array([g.logpsi(x)[0] for x in X]); print('features-direct',np.ptp(l-a))
x=X[0]; v,gr=g.grad(x,1.); e=g.rs*1e-4
for i in (0,5,2*g.n-1): p=x.copy();p[i]+=e;q=x.copy();q[i]-=e; print('  grad',gr[i],(g.grad(p,1.)[0]-g.grad(q,1.)[0])/(2*e))
N=2*g.n; Y=m['Y'][0]
def F(Q): o=np.zeros(len(Q)); eg.lib.logpsiy(len(Q),eg.P(np.ascontiguousarray(Q)),eg.P(o)); return o
l0=F(Y[None])[0]; R=[]
for h in (g.rs*4e-3,g.rs*2e-3): p=F(Y+h*np.eye(N)); q=F(Y-h*np.eye(N)); R.append(((p+q-2*l0).sum()/h**2,(((p-q)/2/h)**2).sum()))
R=[(4*R[1][k]-R[0][k])/3 for k in (0,1)]; print('  E',E[0],1e6/g.n*(m['V'][0]-.5*(R[0]+R[1])))
sc=eg.etascale(g)
for b in (1,9,17,20,26,32,34,39,43):
    if not g.mask()[b]: continue
    z=[]
    for s in (1,-1):
        et=eta.copy(); b2=bf.copy(); d=2e-3
        if b<16: et[b//8,b%8]+=s*d*sc[b%8]
        else: b2[b-16]+=s*d
        eg.setcoef(g,c,et,None,b2,CT); z.append(g.energy(g.measure(X),c))
    print('  par',b,'dE',m['dEe'][:2,b],((z[0][0]-z[1][0])/2/d)[:2],'O',m['oe'][0,b],(z[0][1]-z[1][1])[0]/2/d)

for k in (0,5,40,77):
    if g.ns==1 and c[eg.NL+k]==0: continue
    z=[]
    for s in (1,-1): c2=c.copy(); c2[eg.NL+k]+=s*1e-3; eg.setcoef(g,c2,eta,None,bf,CT); z.append(g.energy(g.measure(X),c2))
    eg.setcoef(g,c,eta,None,bf,CT); E,l=g.energy(m,c); dE=-.5e6/g.n*(m['l'][:,eg.NL+k]+2*m['G'][:,eg.NL+k]@c); print('  three',k,'dE',dE[:2],((z[0][0]-z[1][0])/2e-3)[:2],'O',m['h'][0,eg.NL+k],(z[0][1]-z[1][1])[0]/2e-3)
