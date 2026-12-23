import numpy as np,export,heg,sys,time
n=tuple(int(v) for v in sys.argv[1].split(':')); rs=float(sys.argv[2]); g=export.gas(n,rs); th=heg.transfer(g,sys.argv[3]); g.set(th); X=g.start(128,1); heg.warm(g,X,4,float(sys.argv[4]),1,rounds=8); 
for nl in (3,5,8):
  for e in sys.argv[4:]:
    Y=X.copy(); t=time.time(); acc=[]; T=30; S=np.zeros((T,128))
    m0=None; tr=[]
    for k in range(T): _,a=g.hmc(Y,1,nl,float(e),k); acc.append(a); S[k]=g.measure(Y)['V']
    s=S-S.mean(); ac=[(s[:-l]*s[l:]).mean()/(s*s).mean() for l in (1,2,4,8)]; print(nl,e,'acc',round(np.mean(acc),2),'V autocorr lag1,2,4,8',np.round(ac,2),flush=True)
