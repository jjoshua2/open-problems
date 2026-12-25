# python drop.py PARAMFILE N RS NL EPS : one dense cluster of 6 to 30 electrons in an otherwise ordinary configuration; it must dissolve
import numpy as np,sys,heg,crowd
a=sys.argv; n,rs=int(a[2]),float(a[3]); z=np.load(a[1]); g=heg.Gas(n,rs)
if len(z['avg'])!=g.B.shape[1]: g.noslope()
g.set(z['avg']); X0=z['X']
def start(g,W,seed):
    r=np.random.default_rng(seed); X=[]
    for q in range(W):
        x=X0[r.integers(len(X0))].reshape(-1,3).copy(); k=(6,10,17,25,30,17)[q%6]; c=r.uniform(0,g.L,3); d=x-c; d-=g.L*np.round(d/g.L); i=np.argsort((d**2).sum(1))[:k]; v=r.normal(size=(k,3)); v*=(r.random(k)**(1/3)/np.sqrt((v**2).sum(1)))[:,None]; x[i]=(c+v*k**(1/3)*rs*(.35,.6)[(q//6)%2])%g.L; X.append(x.ravel())
    return np.array(X)
crowd.crowded=start; sys.exit(crowd.run(g,int(a[4]),float(a[5]),60,11,25) and 3)
