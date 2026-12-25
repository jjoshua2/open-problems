import numpy as np,heg,sys,time
n,rs=int(sys.argv[1]),float(sys.argv[2]); g=heg.Gas(n,rs); f,a,b,c=sys.argv[3].split(':'); g.set(g.carry(np.load(f),int(a),float(b),float(c))); X=heg.warm(g,g.start(128,2),6,float(sys.argv[4]),2)
m=g.measure(X); print('E med',np.median(m['E']),m['E'].mean(),m['E'].std())
for nl,eps in [tuple(map(float,q.split(','))) for q in sys.argv[5:]]:
    nl=int(nl); Y=X.copy(); T=12; tr=[]; t=time.time(); ac=0
    for k in range(T): _,a=g.hmc(Y,1,nl,eps,77+k); ac+=a/T; m=g.measure(Y); tr.append(np.c_[m['V'],m['lp'],m['E']])
    tr=np.array(tr); tr=tr-tr.mean((0,1)); r=[(tr[1:]*tr[:-1]).mean((0,1))/(tr**2).mean((0,1))][0]; print(nl,eps,'acc',round(ac,2),'lag1 corr V,lp,E',r.round(2),'tau*cost',(nl*(1+r)/(1-r)).round(0),flush=True)
