# SPDX-License-Identifier: Apache-2.0
"""Bridge sampling comparison, avoiding singular importance weights when nodes move."""
import baseline as b, neural as nn, train_backflow as tr, nodebase as nb
import numpy as np
from numba import njit,prange
import json,time,argparse
@njit(cache=True)
def mix(x,u,c,p,w,bb,a,bc):
 l0=b.logpsi(x,u,c,p)[1];l1=nb.logpsi(x,u,c,p,bc)[1];m=max(l0,l1)
 a0=np.exp(2*(l0-m));a1=np.exp(2*(l1-m));return 2*(m+nn.correction(x,w,bb,a))+np.log(a0+a1),a0/(a0+a1)
@njit(cache=True,parallel=True)
def sample(seeds,starts,u,c,p,w,bb,a,bc,burn,ns,thin):
 vals=np.empty((len(seeds),ns,3));acc=np.zeros(len(seeds))
 for ch in prange(len(seeds)):
  np.random.seed(seeds[ch]);x=starts[ch].copy();l,frac=mix(x,u,c,p,w,bb,a,bc);step=.0064;bo=0;ok=0
  for k in range(burn+ns*thin):
   y=(x+np.random.normal(0.,step,(b.N,2)))%1.;l1,f1=mix(y,u,c,p,w,bb,a,bc)
   if np.log(np.random.random())<l1-l:
    x=y;l=l1;frac=f1
    if k<burn:bo+=1
    else:ok+=1
   if k<burn and (k+1)%200==0:step*=np.exp(.25*(bo/200-.5));bo=0
   if k>=burn and (k-burn)%thin==0:
    i=(k-burn)//thin;e0,_=nn.energy_obs(x,u,c,p,w,bb,a);e1,_=tr.energy_obs(x,u,c,p,w,bb,a,bc);vals[ch,i]=np.array([e0,e1,frac])
  acc[ch]=ok/(ns*thin)
 return vals,acc

def report(v):
 e0,e1,w=v.transpose(2,0,1);w0=w/w.mean();w1=(1-w)/(1-w).mean();m0=(w0*e0).mean();m1=(w1*e1).mean();i0=w0*(e0-m0);i1=w1*(e1-m1);delta=b.stats(i1-i0)
 return dict(baseline=float(m0),candidate=float(m1),delta=float(m1-m0),delta_sem=delta['sem'],delta_blocks=delta['block_sem'],delta_chain_sem=delta['chain_sem'],baseline_sem=b.stats(i0)['sem'],candidate_sem=b.stats(i1)['sem'],weight_ess_base=float(1/(w0*w0).mean()),weight_ess_candidate=float(1/(w1*w1).mean()),mixture_fraction=float(w.mean()),finite=bool(np.isfinite(v).all()))

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--state',required=True);ap.add_argument('--seed',type=int,default=844901);ap.add_argument('--chains',type=int,default=32);ap.add_argument('--samples',type=int,default=768);ap.add_argument('--burn',type=int,default=12000);ap.add_argument('--thin',type=int,default=26);ap.add_argument('--out',default='bridge');a=ap.parse_args();z=np.load(a.state,allow_pickle=False);rng=np.random.default_rng(a.seed);p=[z[k] for k in ('uc','ec','p','w','bb','a','bc')];t=time.monotonic();v,acc=sample(rng.integers(1,2**31-1,a.chains),rng.random((a.chains,b.N,2)),*p,a.burn,a.samples,a.thin);r=report(v);r.update(config=vars(a),acceptance=float(acc.mean()),wall_seconds=time.monotonic()-t);print(json.dumps(r,indent=2),flush=True);open(a.out+'.json','w').write(json.dumps(r,indent=2)+'\n');np.savez_compressed(a.out+'.npz',values=v,acceptance=acc)
if __name__=='__main__':main()
