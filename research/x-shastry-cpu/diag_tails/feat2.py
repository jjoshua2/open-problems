import numpy as np
d=np.load("table_direct07.npz"); TT=d["TT"].astype(float); e=d["e"]; tw=d["tw"]; N=144
t,m,q,s,w,_,_,k=tw
R=TT[:,-1,1]; v=TT[:,-1,2]-w; u=TT[:,-1,0]-m
a=1/(1+(R/q)**2+(v/k)**2)
med=np.median(e); dev=np.abs(e-med); kk=int(np.sqrt(len(e)))
top=np.argsort(dev)[::-1][:kk]
print("a quantiles all", np.quantile(a,[0,.01,.1,.5,.9]).round(3))
print("a quantiles tail", np.quantile(a[top],[0,.1,.5,.9,1]).round(3))
print("tail frac a<0.5", np.mean(a[top]<0.5).round(3), "a<0.1", np.mean(a[top]<0.1).round(3), "all a<0.5", np.mean(a<0.5).round(3))
# high energy tail only
hi=top[e[top]>med]
print("high tail n", len(hi), "a median", np.median(a[hi]).round(3), "frac a<0.5", np.mean(a[hi]<0.5).round(3))
lo=top[e[top]<med]
print("low tail n", len(lo), "a median", np.median(a[lo]).round(3), "frac a<0.5", np.mean(a[lo]<0.5).round(3))
print("R tail high median", np.median(R[hi]).round(1), "low", np.median(R[lo]).round(1))
