# SPDX-License-Identifier: Apache-2.0
import baseline as b
import neural as nn
import bf_features as bf
import nodebase as nb
import numpy as np
from numba import njit,prange
import argparse,json,time
@njit(cache=True)
def logamp(x,u,c,p,w,bb,a,bc):
 y,j=nb.original_terms(x,u,c,p)
 q=nn.descriptors(x)
 v,h=bf.features_from_q(x,q)
 return nb.slater(y+bf.displacement(v,h,bc),j)[1]+np.sum(np.tanh(q@w+bb)@a)
@njit(cache=True)
def energy_obs(x,u,c,p,w,bb,a,bc,joint=False):
 t,_,g,o=nb.kinetic_with_grad(x,u,c,p,bc);gg,ll,neural_obs=nn.corr_derivs(x,w,bb,a)
 if joint:o=np.concatenate((o,neural_obs))
 return t+b.potential(x)/(b.L*b.N)-(ll+2*np.dot(g,gg)+np.dot(gg,gg))/(2*b.L*b.L*b.N),o
@njit(cache=True,parallel=True)
def sample(seeds,starts,u,c,p,w,bb,a,bc,burn,n,thin,step,adapt,joint=False):
 E=np.empty((len(seeds),n));O=np.empty((len(seeds),n,bf.C*bf.H+((nn.D+2)*len(a) if joint else 0)));acc=np.empty(len(seeds));ends=starts.copy();steps=np.empty(len(seeds))
 for ch in prange(len(seeds)):
  np.random.seed(seeds[ch]);x=starts[ch].copy();l=logamp(x,u,c,p,w,bb,a,bc);ok=0;burnok=0;delta=step
  for k in range(burn+n*thin):
   y=(x+np.random.normal(0.,delta,(b.N,2)))%1.;l1=logamp(y,u,c,p,w,bb,a,bc)
   if np.log(np.random.random())<2*(l1-l):
    x=y;l=l1
    if k<burn:burnok+=1
    else:ok+=1
   if adapt and k<burn and (k+1)%200==0:delta*=np.exp(.25*(burnok/200-.5));burnok=0
   if k>=burn and (k-burn)%thin==0:
    j=(k-burn)//thin;E[ch,j],O[ch,j]=energy_obs(x,u,c,p,w,bb,a,bc,joint)
  ends[ch]=x;acc[ch]=ok/(n*thin);steps[ch]=delta
 return E,O,acc,ends,steps

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--init',default='refine_frozen.npz');ap.add_argument('--seed',type=int,default=983121);ap.add_argument('--iters',type=int,default=20);ap.add_argument('--chains',type=int,default=24);ap.add_argument('--samples',type=int,default=128);ap.add_argument('--burn',type=int,default=8000);ap.add_argument('--thin',type=int,default=20);ap.add_argument('--rate',type=float,default=50);ap.add_argument('--reg',type=float,default=.08);ap.add_argument('--trust',type=float,default=.025);ap.add_argument('--out',default='bf');ap.add_argument('--eval',action='store_true');args=ap.parse_args()
 rng=np.random.default_rng(args.seed);z=np.load(args.init,allow_pickle=False);p={k:z[k].copy() for k in ('uc','ec','p','w','bb','a')};bc=z['bc'].copy() if 'bc' in z else np.zeros((bf.C,bf.H));x=rng.random((args.chains,b.N,2));step=.0064;history=[];t0=time.monotonic()
 for i in range(1 if args.eval else args.iters):
  t=time.monotonic();E,O,acc,x,steps=sample(rng.integers(1,2**31-1,args.chains),x,*p.values(),bc,args.burn if i==0 else 500,args.samples,args.thin,step,i==0);r=b.stats(E);r.update(iter=i,acceptance=float(acc.mean()),step=float(steps.mean()),seconds=time.monotonic()-t,elapsed=time.monotonic()-t0);history.append(r);print(json.dumps({k:v for k,v in r.items() if k!='chain_means'}),flush=True);np.savez_compressed(args.out+f'_{i:03d}.npz',**p,bc=bc);open(args.out+'.json','w').write(json.dumps(history,indent=2))
  if args.eval:np.savez_compressed(args.out+'_samples.npz',energies=E,ends=x);break
  O=O.reshape(-1,bc.size);O-=O.mean(0);Y=E.ravel()-E.mean();sd=np.maximum(np.sqrt(np.mean(O*O,0)),.05);Z=O/sd;S=Z.T@Z/len(Z);f=Z.T@Y/len(Z);d=-np.linalg.solve(S+args.reg*np.eye(bc.size),f)*args.rate*b.N;size=float(np.sqrt(max(0,d@S@d)));d*=min(1.,args.trust/max(size,1e-15));d/=sd;d*=min(1.,.015/max(np.max(np.abs(d)),1e-15));bc+=d.reshape(bc.shape);step=float(steps.mean())*np.exp(.25*(acc.mean()-.5));print('update',size,'max',np.max(np.abs(d)),flush=True)
if __name__=='__main__':main()
