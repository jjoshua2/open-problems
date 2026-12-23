import itertools, json, time
import numpy as np
from spin_scalar import *

t0=time.time()
p0 = dict(rho=0.8, w=1.5, beta=0.0, beta_s=0.0, beta_t=0.0, slope=0.5)
X,U,chain,acc = sample('cusp_only', p0, nchains=128, burn=2000, steps=8000, thin=10, seed=11)
print('bank', X.shape, 'acc', round(acc,3), 't', round(time.time()-t0,1), flush=True)
idx=np.random.default_rng(3).choice(len(X),4000,replace=False); idx.sort(); X,U,chain=X[idx],U[idx],chain[idx]
np.savez('bank.npz', X=X, U=U, chain=chain)
psi_bank = psi_vector(X,'cusp_only',p0)[np.arange(len(X)),U]

def reweighted(kind,p):
    psi = psi_vector(X,kind,p)[np.arange(len(X)),U]
    w = (psi/psi_bank)**2
    E = local_energy(X,U,kind,p)
    ess = w.sum()**2/(len(w)*(w**2).sum())
    return float((w*E).sum()/w.sum()), float(ess)

results={}
# common arm scan
best={}
for slope in [0.0,0.25,0.5,0.75,1.0]:
  for rho in [0.4,0.8,1.6]:
    for beta in [-0.4,-0.2,0.0,0.2]:
      p=dict(rho=rho,w=1.5,beta=beta,beta_s=0,beta_t=0,slope=slope)
      e,ess=reweighted('common',p)
      results[f'common s{slope} rho{rho} b{beta}']=(e,ess)
best['common']=min(((v[0],k,v[1]) for k,v in results.items()))
print('best common',best['common'],flush=True)
# cusp_only scan
res2={}
for rho in [0.4,0.8,1.6]:
  for beta in [-0.4,-0.2,0.0,0.2]:
    p=dict(rho=rho,w=1.5,beta=beta,beta_s=0,beta_t=0,slope=0.5)
    res2[f'cusp rho{rho} b{beta}']=reweighted('cusp_only',p)
best['cusp_only']=min(((v[0],k,v[1]) for k,v in res2.items()))
print('best cusp',best['cusp_only'],flush=True)
# full scan around best cusp rho
rho_best=float(best['cusp_only'][1].split('rho')[1].split()[0])
res3={}
for bs in [-0.6,-0.3,0.0,0.3,0.6]:
  for bt in [-0.6,-0.3,0.0,0.3,0.6]:
    for w in [0.8,1.5,2.5]:
      p=dict(rho=rho_best,w=w,beta=0,beta_s=bs,beta_t=bt,slope=0.5)
      res3[f'full rho{rho_best} bs{bs} bt{bt} w{w}']=reweighted('full',p)
best['full']=min(((v[0],k,v[1]) for k,v in res3.items()))
print('best full',best['full'],flush=True)
# none
print('none reweighted', reweighted('none',p0))
json.dump({'best':{k:list(v) for k,v in best.items()},
           'common':results,'cusp':res2,'full':res3}, open('scan.json','w'), indent=1)
print('total t',round(time.time()-t0,1))
