# SPDX-License-Identifier: Apache-2.0
import neural as n
import baseline as b
import state_neural as ns
import jax
jax.config.update('jax_enable_x64', True)
import jax.numpy as j
import numpy as np
import argparse,json

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--state',default='final_state_compressed.npz');args=ap.parse_args();z=np.load(args.state,allow_pickle=False);p={k:z[k] for k in z.files};rng=np.random.default_rng(144006)
 if 'w' not in p:p.update(w=rng.normal(0,.8/np.sqrt(n.D),(n.D,64)),bb=rng.normal(0,.6,64),a=rng.normal(0,.002,64))
 fn=ns.build({'model':'HEG2D','lattice':'square','params':{'N_up':13,'N_dn':13,'rs':50,'twist':'Gamma'}});p0={k:j.asarray(v) for k,v in p.items()};u,c,pb,w,bb,a=[p[k] for k in ('uc','ec','p','w','bb','a')]
 base=ns.base.build({'model':'HEG2D','lattice':'square','params':{'N_up':13,'N_dn':13,'rs':50,'twist':'Gamma'}})
 def corr(x,w,bb,a):
  pp=dict(p0,w=w,bb=bb,a=a);return fn(pp,x.reshape(1,52)*b.L)[1][0]-base(pp,x.reshape(1,52)*b.L)[1][0]
 cg=jax.jit(jax.grad(corr,0));cl=jax.jit(jax.hessian(corr,0));co=jax.jit(jax.grad(corr,(3,2,1)));cf=jax.jit(corr);lp=jax.jit(fn)
 checks=[]
 for i in range(4):
  x=rng.random((26,2));xf=j.asarray(x.ravel());v=n.correction(x,w,bb,a);g,l,o=n.corr_derivs(x,w,bb,a);oo=co(xf,w,bb,a);op=np.concatenate([np.asarray(t).ravel() for t in oo]);cj=float(cf(xf,w,bb,a));gj=np.asarray(cg(xf,w,bb,a));lj=float(j.trace(cl(xf,w,bb,a)));s,log=lp(p0,xf[None]*b.L);xx=x.copy();xx[[0,1]]=xx[[1,0]];s2,log2=lp(p0,xx.reshape(1,52)*b.L);xx=x.copy();xx[3,1]+=1;s3,log3=lp(p0,xx.reshape(1,52)*b.L)
  checks.append(dict(value_abs=abs(v-cj),grad_max=float(np.max(np.abs(g-gj))),lap_abs=abs(l-lj),parameter_gradient_max=float(np.max(np.abs(o-op))),exchange_pass=bool(s2[0]==-s[0] and abs(log2[0]-log[0])<1e-8),periodicity_pass=bool(s3[0]==s[0] and abs(log3[0]-log[0])<1e-8),logpsi_abs=abs(float(log[0])-n.logamp(x,u,c,pb,w,bb,a))))
 print(json.dumps(checks,indent=2));assert all(r['value_abs']<1e-8 and r['grad_max']<1e-7 and r['lap_abs']<1e-5 and r['parameter_gradient_max']<1e-7 and r['exchange_pass'] and r['periodicity_pass'] and r['logpsi_abs']<1e-8 for r in checks)
if __name__=='__main__':main()
