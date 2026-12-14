# SPDX-License-Identifier: Apache-2.0
import baseline as b, neural as nn, nodebase as nb, bf_features as bf, train_backflow as tr
import jax
jax.config.update('jax_enable_x64',True)
import jax.numpy as j
import numpy as np, json, argparse
from state_backflow import build
from state_neural import build as oldbuild
ap=argparse.ArgumentParser();ap.add_argument('--state',default='refine_frozen.npz');args=ap.parse_args();z=np.load(args.state,allow_pickle=False);p={k:z[k] for k in z.files};rng=np.random.default_rng(55177);p.setdefault('bc',rng.normal(0,.001,(6,9)));inst={'model':'HEG2D','lattice':'square','params':{'N_up':13,'N_dn':13,'rs':50,'twist':'Gamma'}};fn=build(inst);old=oldbuild(inst);pj={k:j.asarray(v) for k,v in p.items()};p0=dict(pj,bc=j.zeros((6,9)));u,c,pp,w,bb,a,bc=[p[k] for k in ('uc','ec','p','w','bb','a','bc')]
def log(x,bc):return fn(dict(pj,bc=bc),x.reshape(1,52)*b.L)[1][0]
grad=jax.jit(jax.grad(log,0));hess=jax.jit(jax.hessian(log,0));obs=jax.jit(jax.grad(log,1));report=[]
for _ in range(3):
 x=rng.random((26,2));xf=j.asarray(x.ravel());g=np.asarray(grad(xf,bc));lap=float(j.trace(hess(xf,bc)));ref=-(lap+np.dot(g,g))/(2*b.L*b.L*b.N)+b.potential(x)/(b.L*b.N);e,o=tr.energy_obs(x,u,c,pp,w,bb,a,bc);s,l=fn(pj,xf[None]*b.L);sc,lc=nb.logpsi(x,u,c,pp,bc);s0,l0=fn(p0,xf[None]*b.L);so,lo=old(pj,xf[None]*b.L);xx=x.copy();xx[[0,1]]=xx[[1,0]];s2,l2=fn(pj,xx.reshape(1,52)*b.L);xx=x.copy();xx[0,0]+=1;s3,l3=fn(pj,xx.reshape(1,52)*b.L);r=dict(energy_error=abs(e-ref),parameter_gradient_error=float(np.max(np.abs(o-obs(xf,bc).ravel()))),logpsi_error=abs(float(l[0])-lc-nn.correction(x,w,bb,a)),sign_pass=bool(s[0]==sc),zero_matches=bool(s0[0]==so[0] and abs(l0[0]-lo[0])<1e-8),exchange_pass=bool(s2[0]==-s[0] and abs(l2[0]-l[0])<1e-8),periodicity_pass=bool(s3[0]==s[0] and abs(l3[0]-l[0])<1e-8));report.append(r)
print(json.dumps(report,indent=2),flush=True);assert all(r['energy_error']<1e-8 and r['parameter_gradient_error']<1e-6 and r['logpsi_error']<1e-8 and all(r[k] for k in ('sign_pass','zero_matches','exchange_pass','periodicity_pass')) for r in report)
