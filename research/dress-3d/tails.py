"""Tails of the two energy estimators, and where the largest local energies sit.  python tails.py rs draws"""
import sys
import numpy as np, fn3, time
r,dr=float(sys.argv[1]),int(sys.argv[2]); z=np.load(f"data/dressed14_{sys.argv[1]}.npz"); g=fn3.Gas(14,r); P={k:z[k] for k in fn3.KEYS}; ref={k:z["ref_"+k] for k in fn3.KEYS}; D,T=z["D"],float(z["T"]); t=time.time()
xs,a=g.sample(P,z["x"],77,30,dr,16,.06,T=T,D=D,ref=ref); X=xs.reshape(-1,14,3); o=g.ev(P,X); print("sampled",len(X),time.time()-t,flush=True)
A,G,LA,CR=g.factor(ref,D,X,0,front=P)[:4]; loc=o["E"]+g.K*(T*LA+2*T*CR-T*T*G); h=o["E"]+T*T*g.K*G; print("evaluated",time.time()-t)
for nm,e in (("full",loc),("front",o["E"]),("gradform",h),("T K lapA",g.K*T*LA),("cross",2*g.K*T*CR),("K T2 G",g.K*T*T*G)):
    d=np.sort(np.abs(e-np.median(e)))[::-1]; print(nm,"hill",[(k,round(1/np.mean(np.log(d[:k]/d[k])),2)) for k in (20,64,200,600)],"mean %.1f sd %.0f"%(e.mean(),e.std()),"top",d[:6].round())
L=g.C.L; i=np.argsort(-np.abs(loc-np.median(loc)))[:16]; up=np.arange(14)<7
for j in i:
    dd=X[j][:,None]-X[j][None]; dd-=L*np.round(dd/L); R=np.sqrt((dd**2).sum(-1))+99*np.eye(14); s=np.where(up[:,None]==up,R,99); u=np.where(up[:,None]!=up,R,99)
    print("E %.0f front %.0f lapA %.0f cross %.0f G %.0f | node dist %.4f A/w %.2f like %.3f unlike %.3f val %.1f"%(loc[j],o["E"][j],g.K*T*LA[j],2*g.K*T*CR[j],-g.K*T*T*G[j],1/np.sqrt(o["g2"][j]),A[j]/D[1],s.min(),u.min(),o["val"][j]))
