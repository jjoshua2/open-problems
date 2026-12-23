import json, numpy as np
from spin_scalar import *
arms={
 'none':('none',dict(rho=0.8,w=1.5,beta=0,beta_s=0,beta_t=0,slope=0.5)),
 'common_best':('common',dict(rho=2.4,w=1.5,beta=0.0,beta_s=0,beta_t=0,slope=0.5)),
 'full_delta0':('full',dict(rho=0.8,w=4.0,beta=0,beta_s=-0.75,beta_t=-0.75,slope=0.5)),
 'full_delta06':('full',dict(rho=1.2,w=4.0,beta=0,beta_s=-0.15,beta_t=-0.75,slope=0.5)),
 'full_delta03':('full',dict(rho=1.2,w=4.0,beta=0,beta_s=-0.30,beta_t=-0.60,slope=0.5)),
}
out={}
for name,(kind,p) in arms.items():
    X,U,chain,acc=sample(kind,p,nchains=128,burn=2000,steps=10000,thin=10,seed=101)
    idx=np.random.default_rng(5).choice(len(X),8000,replace=False); idx.sort()
    E,se,std,_=energy_estimate(X[idx],U[idx],chain[idx],kind,p)
    out[name]=dict(E=E,se=se,std=std,acc=acc,params=p,kind=kind)
    print(name,round(E,5),'+/-',round(se,5),'std',round(std,3),'acc',round(acc,3),flush=True)
json.dump(out,open('confirm.json','w'),indent=1)
