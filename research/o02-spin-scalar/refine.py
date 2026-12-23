import json, numpy as np
from spin_scalar import *
d=np.load('bank.npz'); X,U,chain=d['X'],d['U'],d['chain']
p0=dict(rho=0.8,w=1.5,beta=0,beta_s=0,beta_t=0,slope=0.5)
psi_bank=psi_vector(X,'cusp_only',p0)[np.arange(len(X)),U]
def rw(kind,p):
    psi=psi_vector(X,kind,p)[np.arange(len(X)),U]
    w=(psi/psi_bank)**2; E=local_energy(X,U,kind,p)
    ess=w.sum()**2/(len(w)*(w**2).sum())
    # chain-block SE of reweighted mean (approx, chains from bank)
    num=np.array([ (w[chain==c]*E[chain==c]).sum() for c in range(128)])
    den=np.array([ w[chain==c].sum() for c in range(128)])
    jk=np.array([ (num.sum()-num[c])/(den.sum()-den[c]) for c in range(128)])
    se=np.sqrt(127*np.sum((jk-jk.mean())**2))
    return float((w*E).sum()/w.sum()), float(se), float(ess)
out={}
# common refine
for slope in [0.5,0.625,0.75,0.875,1.0]:
 for rho in [1.2,1.6,2.4]:
  for beta in [-0.3,-0.15,0.0]:
   for w in [1.5,2.5]:
    p=dict(rho=rho,w=w,beta=beta,beta_s=0,beta_t=0,slope=slope)
    out[f'common s{slope} rho{rho} b{beta} w{w}']=rw('common',p)
print('best common',min((v[0],k,v) for k,v in out.items()),flush=True)
# full: mean beta and split delta=bs-bt
out2={}
for rho in [0.8,1.2,1.6]:
 for mean in [-0.75,-0.6,-0.45]:
  for delta in [-0.6,-0.3,0.0,0.3,0.6]:
   for w in [1.5,2.5,4.0]:
    p=dict(rho=rho,w=w,beta=0,beta_s=mean+delta/2,beta_t=mean-delta/2,slope=0.5)
    out2[f'full rho{rho} mean{mean} delta{delta} w{w}']=rw('full',p)
print('best full',min((v[0],k,v) for k,v in out2.items()),flush=True)
# delta=0 slice best (cusp split only)
print('best full delta0',min((v[0],k,v) for k,v in out2.items() if 'delta0.0' in k))
json.dump({'common':out,'full':out2},open('refine.json','w'),indent=1)
