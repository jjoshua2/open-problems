import numpy as np
d=np.load("table_direct07.npz"); TT=d["TT"].astype(float); X=d["X"]; tw=d["tw"]; N=144
import cells
L,M,b,J=cells.cell("ss-12x12-0.7"); b=np.array(b); J=np.array(J)
t,m,q,s,w,_,_,k = tw
def Fraw(T):
    u=T[...,0]-m; v=T[...,2]-w
    a=1/(1+(T[...,1]/q)**2+(v/k)**2)
    sp=s/(1+1e-10*(T[...,1]/q)**2)
    return np.exp(np.minimum(300, a*(-t*u+sp*v)))*(1+(1-a)*(-t*u+sp*(v+u*u)))
F0=Fraw(TT)
def hill(x,k):
    y=np.sort(np.abs(x-np.median(x)))[::-1]; return 1/np.mean(np.log(y[:k]/y[k]))
def evaluate(name, G):
    h=TT[:,:-1,3]
    ratio=np.where(h!=0, G[:,:-1]/G[:,-1:], 0)
    diag=(np.where(X[:,b[:,0]]==X[:,b[:,1]],1,-1)*J/4).sum(1)
    e=(diag+(h*ratio).sum(1))/N
    wgt=(G[:,-1]/F0[:,-1])**2; wgt/=wgt.mean()
    ew=np.sum(wgt*e)/len(e)
    rng=np.random.default_rng(0)
    idx=rng.choice(len(e), size=len(e), p=wgt/wgt.sum())
    es=e[idx]
    kk=int(np.sqrt(len(e)))
    ess=wgt.sum()**2/np.sum(wgt**2)/len(wgt)
    print(f"{name:22s} E {ew:.6f} hill {hill(es,kk):.2f} hill1% {hill(es,len(e)//100):.2f} sd {np.sqrt(np.sum(wgt*(e-ew)**2)/len(e)):.5f} ess {ess:.2f} max {es.max():.3f} min {es.min():.3f}")
eval_base=F0
evaluate("base", F0)
for A in (3,5,8,12,20,40):
    evaluate(f"tanh A={A}", A*np.tanh(F0/A))
for A in (5,10,20,40):
    evaluate(f"alg A={A}", F0/np.sqrt(1+(F0/A)**2))
# cap only the exponential part? 
for p in (0.5, 0.7, 0.85):
    evaluate(f"power {p}", np.sign(F0)*np.abs(F0)**p)
