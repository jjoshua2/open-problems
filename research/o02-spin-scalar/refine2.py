import json, numpy as np
from spin_scalar import *
p_bank=dict(rho=0.8,w=4.0,beta=0,beta_s=-0.75,beta_t=-0.75,slope=0.5)
X,U,chain,acc=sample('full',p_bank,nchains=128,burn=2000,steps=10000,thin=10,seed=202)
idx=np.random.default_rng(6).choice(len(X),6000,replace=False); idx.sort()
X,U,chain=X[idx],U[idx],chain[idx]
psi_bank=psi_vector(X,'full',p_bank)[np.arange(len(X)),U]
def rw(kind,p):
    psi=psi_vector(X,kind,p)[np.arange(len(X)),U]
    w=(psi/psi_bank)**2; E=local_energy(X,U,kind,p)
    ess=w.sum()**2/(len(w)*(w**2).sum())
    return float((w*E).sum()/w.sum()), float(ess)
out={}
for delta in [-0.6,-0.4,-0.2,-0.1,0.0,0.1,0.2]:
    p=dict(p_bank); p['beta_s']=-0.75+delta/2; p['beta_t']=-0.75-delta/2
    out[f'delta{delta}']=rw('full',p); print('delta',delta,out[f'delta{delta}'],flush=True)
for rho in [0.5,0.65,0.8,1.0,1.3]:
    p=dict(p_bank); p['rho']=rho; out[f'rho{rho}']=rw('full',p); print('rho',rho,out[f'rho{rho}'],flush=True)
for mean in [-0.95,-0.85,-0.75,-0.65,-0.55]:
    p=dict(p_bank); p['beta_s']=mean; p['beta_t']=mean; out[f'mean{mean}']=rw('full',p); print('mean',mean,out[f'mean{mean}'],flush=True)
for w_ in [2.0,3.0,4.0,6.0]:
    p=dict(p_bank); p['w']=w_; out[f'w{w_}']=rw('full',p); print('w',w_,out[f'w{w_}'],flush=True)
# common arm from this bank (matched bulk, slope scan) - ESS check
for slope in [1/3,0.5,0.75,1.0]:
    p=dict(rho=0.8,w=4.0,beta=-0.75,beta_s=0,beta_t=0,slope=slope)
    out[f'common_matched_s{slope}']=rw('common',p); print('common matched',slope,out[f'common_matched_s{slope}'],flush=True)
json.dump(out,open('refine2.json','w'),indent=1)
