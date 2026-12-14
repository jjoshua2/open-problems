# SPDX-License-Identifier: Apache-2.0
"""Fresh-chain common-sample comparison by importance sampling from frozen base."""
import neural as n
import baseline as b
import numpy as np
from numba import njit,prange
import json,time,argparse
@njit(cache=True,parallel=True)
def paired(seeds,x0,u,c,p,w,bb,a,burn,ns,thin):
    vals=np.empty((len(seeds),ns,3)); acc=np.zeros(len(seeds))
    for ch in prange(len(seeds)):
        np.random.seed(seeds[ch]);x=x0[ch].copy();_,l=b.logpsi(x,u,c,p);step=.0064;burnok=0;ok=0
        for k in range(burn+ns*thin):
            y=(x+np.random.normal(0.,step,(n.N,2)))%1.;_,l1=b.logpsi(y,u,c,p)
            if np.log(np.random.random())<2*(l1-l):
                x=y;l=l1
                if k<burn:burnok+=1
                else:ok+=1
            if k<burn and (k+1)%200==0:
                step*=np.exp(.25*(burnok/200-.5));burnok=0
            if k>=burn and (k-burn)%thin==0:
                j=(k-burn)//thin;t,_,g=b.kinetic_with_grad(x,u,c,p);gg,ll,_=n.corr_derivs(x,w,bb,a);e=t+b.potential(x)/(n.L*n.N);ee=e-(ll+2*np.dot(g,gg)+np.dot(gg,gg))/(2*n.L*n.L*n.N)
                vals[ch,j,0]=e;vals[ch,j,1]=ee;vals[ch,j,2]=2*n.correction(x,w,bb,a)
        acc[ch]=ok/(ns*thin)
    return vals,acc

def report(vals):
    old,new,logw=vals.transpose(2,0,1);w=np.exp(logw-logw.max());w/=w.mean();oldm=old.mean();newm=(w*new).mean();delta=newm-oldm
    # Ratio-estimator influence, including covariance with the old energy.
    infl=w*(new-newm)-(old-oldm);s=b.stats(infl);new_s=b.stats(w*(new-newm));old_s=b.stats(old)
    return dict(baseline=float(oldm),candidate=float(newm),delta=float(delta),delta_sem=s['sem'],candidate_sem=new_s['sem'],baseline_sem=old_s['sem'],weight_ess_fraction=float(1/(w*w).mean()),max_weight=float(w.max()),log_weight_sd=float(logw.std()),delta_blocks=s['block_sem'],delta_chain_sem=s['chain_sem'])

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--state',required=True);ap.add_argument('--seed',type=int,default=780922);ap.add_argument('--chains',type=int,default=48);ap.add_argument('--samples',type=int,default=768);ap.add_argument('--burn',type=int,default=16000);ap.add_argument('--thin',type=int,default=30);ap.add_argument('--out',default='paired');args=ap.parse_args()
    z=np.load(args.state,allow_pickle=False);p=[z[k] for k in ('uc','ec','p','w','bb','a')];rng=np.random.default_rng(args.seed);t=time.monotonic();cpu=time.process_time();v,a=paired(rng.integers(1,2**31-1,args.chains),rng.random((args.chains,n.N,2)),*p,args.burn,args.samples,args.thin);r=report(v);r.update(config=vars(args),acceptance=float(a.mean()),wall_seconds=time.monotonic()-t,cpu_seconds=time.process_time()-cpu);print(json.dumps(r,indent=2));open(args.out+'.json','w').write(json.dumps(r,indent=2)+'\n');np.savez_compressed(args.out+'.npz',values=v,acceptance=a)
if __name__=='__main__':main()
