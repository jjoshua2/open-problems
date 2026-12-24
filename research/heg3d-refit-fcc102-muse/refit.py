"""One adapted N-07/X-refit round on fcc102 PR126 packaged state (Muse).
Params: theta36 (u/p/eta) + alpha6 bounded crowding. Direct samples from
packaged state (chains from final_state.npz, re-equilibrated), SR/LM step
with column standardization, held-out chains reweighted step choice.
Saves round0.npz with samples/eloc/Ok so step analysis is reproducible.
"""
import os, sys, json, time
os.environ.setdefault("OPENBLAS_NUM_THREADS","1"); os.environ.setdefault("OMP_NUM_THREADS","1")
import numpy as np
sys.path.insert(0,"/home/hatch/workspace/qmbl-freefirst-upgrade/fcc102b2")
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import fcc102 as F, c3, c3analytic

def logabs_all(theta, alpha, x):
    la=F.logabs_fast(theta,x)
    if np.any(alpha!=0):
        d=F.mic_d(x.reshape(-1,F.N,3)); dist=np.linalg.norm(d,axis=-1)
        la=la+c3.logabs(alpha,d,dist)[0]
    return la

def mcmc(theta,alpha,x,la,n_sweep,step,rng,collect_every=0):
    x=np.array(x,float); la=np.array(la,float); samples=[]; acc=0.0
    for sw in range(n_sweep):
        prop=x+step*rng.standard_normal(x.shape)
        la_p=logabs_all(theta,alpha,prop)
        ok=np.log(rng.uniform(size=len(x)))<2*(la_p-la)
        x[ok]=prop[ok]; la[ok]=la_p[ok]; acc+=ok.mean()
        if collect_every and (sw+1)%collect_every==0: samples.append(x.copy())
    return x,la,acc/n_sweep,(np.stack(samples,1) if samples else None)

def eloc_ok_all(theta,alpha,xs):
    """E (Ha), Ok (n,42). c3 kinetic via c3jax if alpha!=0 else zero."""
    es=[]; oks=[]
    for s in range(0,len(xs),8):
        xb=xs[s:s+8]
        la,g,lap,Ok=F.base_kernel(theta,xb,need_ok=True)
        e=-0.5*(lap+np.sum(g*g,axis=(1,2)))+F.ewald_np(xb)
        d=F.mic_d(xb.reshape(-1,F.N,3)); dist=np.linalg.norm(d,axis=-1)
        _,phi,w=c3.logabs(alpha,d,dist)
        if np.any(alpha!=0):
            gc,lc,_,_=c3analytic.grad_lap(alpha,d,dist)
            e=e-0.5*(lc+2*np.sum(g*gc,axis=(1,2))+np.sum(gc*gc,axis=(1,2)))
        es.append(e); oks.append(np.concatenate([Ok,c3.ok(alpha,phi,w)],axis=1))
        print(f" eloc {s+len(xb)}/{len(xs)}",flush=True)
    return np.concatenate(es),np.concatenate(oks)

def main():
    t0=time.time(); rng=np.random.default_rng(int(os.environ.get("SEED","20261223")))
    src=os.environ.get("SRC","")
    if src:
        d=np.load(src); theta=d["theta"].copy(); alpha=d["alpha"].copy()
        x=d["x"].copy(); step=float(d["step"])
    else:
        z=np.load("/home/hatch/workspace/qmbl-freefirst-upgrade/fcc102b2/submission-fcc102b2/params.npz")
        theta=z["theta36"].copy(); alpha=np.zeros(6)
        d=np.load("/home/hatch/workspace/qmbl-freefirst-upgrade/fcc102b2/final_state.npz")
        x=d["x"].copy(); step=float(d["step"])
    la=logabs_all(theta,alpha,x)
    x,la,acc,_=mcmc(theta,alpha,x,la,int(os.environ.get('WARM','200')),step,rng)  # re-equilibrate
    print("warm acc",acc,"sec",round(time.time()-t0,1),flush=True)
    x,la,acc,samp=mcmc(theta,alpha,x,la,500,step,rng,collect_every=20)
    print("collect acc",acc,"samp",samp.shape,"sec",round(time.time()-t0,1),flush=True)
    xs=samp.reshape(-1,306)
    np.savez(os.environ.get("OUT","round0")+"_samp.npz",theta=theta,alpha=alpha,x=x,la=la,step=step,samp=samp)
    e,Ok=eloc_ok_all(theta,alpha,xs)
    ec=e.reshape(24,-1)
    print("E uHa/e",e.mean()/102*1e6,"chain SE",ec.mean(1).std(ddof=1)/np.sqrt(24)/102*1e6,
          "std",e.std(ddof=1)/102*1e6,"sec",round(time.time()-t0,1),flush=True)
    np.savez(os.environ.get("OUT","round0")+".npz",theta=theta,alpha=alpha,x=x,la=la,step=step,samp=samp,e=e,Ok=Ok)
    # SR step on fit chains 0-11, held-out 12-23 reweighted
    fit=np.arange(24)<12
    fi=np.repeat(fit,samp.shape[1]); hi=~fi
    def step_for(mask,lr,reg=3e-3):
        O=Ok[mask]; ee=e[mask]; Oc=O-O.mean(0); scale=np.sqrt(np.mean(Oc**2,0))+1e-300
        Os=Oc/scale; S=Os.T@Os/len(ee); Fv=Os.T@(ee-ee.mean())/len(ee)
        ds=np.linalg.solve(S+reg*np.eye(42),-lr*Fv)
        nrm=np.linalg.norm(ds)
        if nrm>1.2: ds*=1.2/nrm
        return ds/scale,scale,np.linalg.norm(ds)
    out={}
    for lr in (0.1,0.25,0.5,1.0):
        delta,scale,dn=step_for(fi,lr)
        # held-out reweighted energy: need eloc at new params approx via
        # linear response is NOT used; report reweight ESS + first-order
        # predicted gain -lr*F.S^-1.F form via cov(Ok,e).delta on held-out
        logw=2*(Ok[hi]@delta); logw-=logw.max(); w=np.exp(logw)
        ess=float(w.sum()**2/np.sum(w*w)/len(w))
        # reweighted E with OLD eloc is biased (eloc changes); use as screen only
        gain_pred=float(-2*np.mean((Ok[hi]-Ok[hi].mean(0))@(delta)*(e[hi]-e[hi].mean()))/102*1e6)
        out[str(lr)]=dict(dnorm_std=float(dn),ess_heldout=ess,
                          first_order_gain_uHa=gain_pred,
                          delta_theta_norm=float(np.linalg.norm(delta[:36])),
                          delta_alpha=delta[36:].tolist())
        print("lr",lr,out[str(lr)],flush=True)
    json.dump(out,open(os.environ.get("OUT","round0")+"_step.json","w"),indent=1)
    print("total sec",round(time.time()-t0,1))

if __name__=="__main__": main()
