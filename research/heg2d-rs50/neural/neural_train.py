# SPDX-License-Identifier: Apache-2.0
import neural as nn
import baseline as b
import numpy as np
import argparse,json,time

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--init',default='final_state_compressed.npz');ap.add_argument('--width',type=int,default=64);ap.add_argument('--seed',type=int,default=934073);ap.add_argument('--iters',type=int,default=30);ap.add_argument('--chains',type=int,default=24);ap.add_argument('--samples',type=int,default=128);ap.add_argument('--thin',type=int,default=20);ap.add_argument('--burn',type=int,default=8000);ap.add_argument('--rate',type=float,default=100.);ap.add_argument('--reg',type=float,default=.10);ap.add_argument('--trust',type=float,default=.045);ap.add_argument('--readout-iters',type=int,default=6);ap.add_argument('--out',default='nn');ap.add_argument('--eval',action='store_true');args=ap.parse_args()
 rng=np.random.default_rng(args.seed);z=np.load(args.init,allow_pickle=False);u,c,p=[z[k].copy() for k in ('uc','ec','p')];H=args.width
 if 'w' in z:w,bb,a=[z[k].copy() for k in ('w','bb','a')];H=len(a)
 else:w=rng.normal(0,.8/np.sqrt(nn.D),(nn.D,H));bb=rng.normal(0,.6,H);a=np.zeros(H)
 if args.eval: args.iters=1
 x=rng.random((args.chains,nn.N,2));step=.0064;history=[];t0=time.monotonic()
 for i in range(args.iters):
  t=time.monotonic();E,O,acc,x,steps=nn.sample(rng.integers(1,2**31-1,args.chains),x,u,c,p,w,bb,a,args.burn if i==0 else 500,args.samples,args.thin,step,i==0)
  r=b.stats(E);r.update(iter=i,acceptance=float(acc.mean()),step=float(steps.mean()),seconds=time.monotonic()-t,elapsed=time.monotonic()-t0,eval=args.eval);history.append(r);print(json.dumps({k:v for k,v in r.items() if k!='chain_means'}),flush=True)
  np.savez_compressed(args.out+f'_{i:03d}.npz',uc=u,ec=c,p=p,w=w,bb=bb,a=a);open(args.out+'.json','w').write(json.dumps(history,indent=2))
  if args.eval:np.savez_compressed(args.out+'_samples.npz',energies=E,ends=x);break
  O=O.reshape(-1,(nn.D+2)*H);O=O-O.mean(axis=0);Y=E.ravel()-E.mean()
  k=H if i<args.readout_iters else (nn.D+2)*H;O=O[:,:k]
  sd=np.maximum(np.sqrt(np.mean(O*O,axis=0)),.015);Z=O/sd;S=Z.T@Z/len(Z);f=Z.T@Y/len(Z)
  d=-np.linalg.solve(S+args.reg*np.eye(k),f)*args.rate*nn.N
  size=float(np.sqrt(max(0,d@S@d)));d*=min(1.,args.trust/max(size,1e-15));d/=sd
  d*=min(1.,.12/max(np.max(np.abs(d)),1e-15));a+=d[:H]
  if k>H:bb+=d[H:2*H];w+=d[2*H:].reshape(nn.D,H)
  step=float(steps.mean())*np.exp(.25*(acc.mean()-.5));print('update',size,'max',np.max(np.abs(d)),flush=True)
if __name__=='__main__':main()
