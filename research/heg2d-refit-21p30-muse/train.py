import numpy as np, time, json, sys, model as M

def sr_candidate(theta,bank,E,ridge=0.01):
    C,R,_=bank.shape; X=bank.reshape(-1,42); e=E.ravel()
    Os=[]
    for i in range(0,len(X),128):
        Os.append(np.array(M.batch_dtheta(theta,X[i:i+128])))
    O=np.concatenate(Os); Oc=O-O.mean(0); ec=e-e.mean()
    rms=np.sqrt((Oc**2).mean(0)); rms[rms==0]=1
    Os_=Oc/rms
    S=Os_.T@Os_/len(X); g=Os_.T@ec/len(X)
    ds=-np.linalg.solve(S+ridge*np.eye(35),g)
    snorm=np.sqrt(max(ds@S@ds,0))
    pred_gain=-(2*g@ds)  # first-order dE (Ha/e) for full ds; negative = gain
    print(f'SR snorm {snorm:.3e} pred dE full {pred_gain*1e6:.2f} uHa gradnorm {np.linalg.norm(g)*1e6:.2f}',flush=True)
    return ds,rms,S,g

def eval_candidate(theta_c,bank,E_cur,lg_cur,subset=1024):
    C,R,_=bank.shape; Xall=bank.reshape(-1,42); idx=np.linspace(0,len(Xall)-1,subset).astype(int); X=Xall[idx]
    lg=np.array(M.batch_logabs(theta_c,X))
    bank_s=X.reshape(32,-1,42)
    Ec,Kc,_=M.energies(theta_c,bank_s,chunk=24)
    w=np.exp(2*(lg-lg_cur[idx])); w=w/w.mean()
    ess=(w.sum()**2)/(len(w)*np.sum(w**2))
    Erew=np.sum(w*Ec.ravel())/np.sum(w)
    return Erew,ess,Ec

def run_round(theta,X0,seed,label,burn=100,record=48):
    t=time.time()
    bank,X=M.sample(theta,nchains=96,burn=burn,record=record,thin=1,eps=1.6,nstep=8,seed=seed,X0=X0)
    print(label,'sample t',time.time()-t,flush=True)
    np.savez(f'{label}-bank.npz',bank=bank,X=X,theta=theta)
    t=time.time(); E,K,Lg=M.energies(theta,bank,chunk=24)
    print(label,'energies t',time.time()-t,flush=True)
    m,se,sd,cm=M.chain_stats(E)
    print(f'{label} E {m*1e6:.2f} +- {se*1e6:.2f} sd {sd*1e6:.1f} kin {K.mean()*1e6:.1f} logabs {Lg.mean():.2f} chainmin {cm.min()*1e6:.1f} chainmax {cm.max()*1e6:.1f}',flush=True)
    np.savez(f'{label}.npz',bank=bank,X=X,E=E,K=K,Lg=Lg,theta=theta)
    return bank,X,E,Lg,m,se

if __name__=='__main__':
    theta,z=M.seed_theta(); X0=None
    start=int(sys.argv[1]) if len(sys.argv)>1 else 0
    rounds=int(sys.argv[2]) if len(sys.argv)>2 else 3
    if start>0:
        d=np.load(f'round{start-1}-next.npz'); theta,X0=d['theta'],d['X']
    import os
    for r in range(start,start+rounds):
        if os.environ.get('REUSE') and os.path.exists(f'round{r}.npz'):
            d=np.load(f'round{r}.npz'); bank,X,E,Lg=d['bank'],d['X'],d['E'],d['Lg']; theta=d['theta']
            m,se,sd,cm=M.chain_stats(E); print(f'reuse round{r} E {m*1e6:.2f} +- {se*1e6:.2f}',flush=True)
        else:
            bank,X,E,Lg,m,se=run_round(theta,X0,seed=100+r,label=f'round{r}',burn=100 if r==0 else 60)
        ds,rms,S,g=sr_candidate(theta,bank,E)
        lg_cur=Lg.ravel()
        best=None
        for target in (0.03,0.06,0.1):
            scale=target/np.sqrt(max(ds@S@ds,1e-30))
            theta_c=theta+(ds*scale)/rms
            Erew,ess,Ec=eval_candidate(theta_c,bank,E,lg_cur,subset=1024)
            print(f' cand snorm {target} scale {scale:.3f} reweighted E {Erew*1e6:.2f} gain {(m-Erew)*1e6:.2f} ESS {ess:.3f}',flush=True)
            if best is None or Erew<best[0]: best=(Erew,target,theta_c)
        print(f'round{r} choose snorm {best[1]} reweighted {best[0]*1e6:.2f}',flush=True)
        theta=best[2]; X0=X
        np.savez(f'round{r}-next.npz',theta=theta,X=X0)
    print('final theta',theta)
