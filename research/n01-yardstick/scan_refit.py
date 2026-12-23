"""Paired reweighted scans at rs=50/100 on iter2 bank subset:
sigma (orbital width), backflow scale, density-coeff scale, envelope scale.
Weights from logpsi difference vs base state; E_loc(rs) from components.
"""
import numpy as np, json, math, time
import vm2_base as vm
from state import load_params, DensityFast, N
from fast_eloc import eloc_fast

theta0,b0,shape,d0 = load_params('iter2')
cfgs=[]; chain=[]
for c in range(20):
    d=np.load(f'../qmbl-pencil-iter2/chain_iter2_{c}.npz')
    idx=np.linspace(0,len(d['configs'])-1,50).astype(int)
    cfgs.extend(d['configs'][idx]); chain.extend([c]*50)
cfgs=np.array(cfgs); chain=np.array(chain)
EW=np.array([vm.ewald(X) for X in cfgs])

def eval_params(theta,b,dvec):
    dens=DensityFast(dvec); E90=np.empty(len(cfgs)); LP=np.empty(len(cfgs))
    for i,X in enumerate(cfgs):
        E,_,lp,_,_=eloc_fast(X,theta,b,shape,dens); E90[i]=E; LP[i]=lp
    return E90,LP

def energy(rs,E90):
    kin=E90*N*8100/1e6-90*EW
    return 1e6/rs**2*(kin+rs*EW)/N

E90_base,LP_base=eval_params(theta0,b0,d0)
out={}
cands={}
for s in (0.85,1.0,1.15,1.3,1.5):
    th=theta0.copy(); th[0]+=math.log(s); cands[f'sigma_x{s}']=(th,b0,d0)
for s in (0.0,0.5,1.5):
    cands[f'backflow_x{s}']=(theta0,b0*s,d0)
for s in (0.0,0.5,1.5,2.0):
    cands[f'density_x{s}']=(theta0,b0,d0*s)
for s in (0.7,1.3):
    th=theta0.copy(); th[2:]*=s; cands[f'envelope_x{s}']=(th,b0,d0)
# combined guess for rs50: wider orbitals + weaker density
th=theta0.copy(); th[0]+=math.log(1.3); cands['sigma1.3+density0.5']=(th,b0,d0*0.5)
th=theta0.copy(); th[0]+=math.log(1.5); cands['sigma1.5+density0.5']=(th,b0*0.5,d0*0.5)

for name,(th,b,dv) in cands.items():
    E90,LP=eval_params(th,b,dv)
    lw=2*(LP-LP_base); lw-=lw.max(); w=np.exp(lw); ess=w.sum()**2/np.sum(w**2)/len(w)
    rec={'ess_frac':float(ess)}
    for rs in (50,100):
        E=energy(rs,E90); Eb=energy(rs,E90_base)
        rec[f'E{rs}']=float(np.sum(w*E)/np.sum(w))
        rec[f'base{rs}']=float(Eb.mean())
        rec[f'diff{rs}']=float(np.sum(w*E)/np.sum(w)-Eb.mean())
    out[name]=rec; print(name,rec,flush=True)
json.dump(out,open('scan.json','w'),indent=1)
