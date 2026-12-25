import numpy as np,heg,export,ctypes,sys,time
from heg import *
f,n,rs=sys.argv[1],int(sys.argv[2]),float(sys.argv[3]); g,th,z=export.load(f,n,rs); g.set(th); W=512; X0=np.tile(z['X'],(2,1))[:W].copy(); W=len(X0); la=np.zeros(W); a=np.zeros(W); T=int(sys.argv[4])
def rep(l,R,ac,t): R=np.array(R); E,d=R[:,0],R[:,1]-R[:,2]; print(l,f'acc {ac:.2f} E {E.mean():.1f}+-{E.mean(0).std()/W**.5:.1f} Kl-Kg {d.mean():.0f}+-{d.mean(0).std()/W**.5:.0f}  Kg quantile99.9 {np.quantile(R[:,2],.999):.0f} max {R[:,2].max():.0f} Kl {R[:,1].mean():.1f}  {t:.0f}s',flush=True)
for mode,st in ((0,float(sys.argv[5])*rs),(1,float(sys.argv[6])*rs)):
    X=X0.copy(); t=time.time(); R=[]; lib.metro(W,P(X),P(la),15*n,D(st),mode,ctypes.c_uint64(5),P(a))
    for k in range(T): lib.metro(W,P(X),P(la),n,D(st),mode,ctypes.c_uint64(100+k),P(a)); m=g.measure(X); R.append((m['E'],m['Kl'],m['Kg']))
    rep(('all','one')[mode],R,a.mean(),time.time()-t)
X=X0.copy(); R=[]; t=time.time()
for k in range(T): _,ac=g.hmc(X,2,4,.075*rs,50+k); m=g.measure(X); R.append((m['E'],m['Kl'],m['Kg']))
rep('hmc',R,ac,time.time()-t)
