import json, numpy as np
from spin_scalar import *
base=dict(rho=0.8,w=4.0,beta=0,beta_s=-0.75,beta_t=-0.75,slope=0.5)
arms={
 'full_delta0_repeat':('full',dict(base)),
 'full_delta-02':('full',dict(base,beta_s=-0.85,beta_t=-0.65)),
 'full_delta-03':('full',dict(base,beta_s=-0.90,beta_t=-0.60)),
 'common_matched_s075':('common',dict(rho=0.8,w=4.0,beta=-0.75,beta_s=0,beta_t=0,slope=0.75)),
}
out={}
for name,(kind,p) in arms.items():
    X,U,chain,acc=sample(kind,p,nchains=128,burn=2000,steps=10000,thin=10,seed=303)
    idx=np.random.default_rng(7).choice(len(X),8000,replace=False); idx.sort()
    E,se,std,_=energy_estimate(X[idx],U[idx],chain[idx],kind,p)
    out[name]=dict(E=E,se=se,std=std,acc=acc,params=p,kind=kind)
    print(name,round(E,5),'+/-',round(se,5),'std',round(std,3),flush=True)
json.dump(out,open('confirm2.json','w'),indent=1)
