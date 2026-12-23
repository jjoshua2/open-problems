import numpy as np, json
rng=np.random.default_rng(20261223)
# Quadratic E=0.5 sum lam_i (th_i-th*_i)^2, start 0. g=-lam*th*, ghat=g+eps, eps~N(0,sig_i^2)
# step d_i=-alpha_i ghat_i/lam_i. Gain_i(alpha)=alpha*w_i-0.5 alpha^2 w_i(1+1/SNR_i), w_i=g_i^2/lam_i
# optimal alpha_i*=SNR/(1+SNR). Plug-in: alpha=max(ghat^2-sig^2,0)/ghat^2
def trial(n=40, regime="early", rounds=1, cap=None, curv_noise=0.0):
    lam=np.logspace(2,-2,n)  # curvature spectrum
    if regime=="early":   # few resolved, many unresolved: signal concentrated
        snr=np.concatenate([np.full(5,100.),np.full(10,4.),np.full(n-15,0.25)])
    elif regime=="late":
        snr=np.full(n,1.0)
    elif regime=="mixed":
        snr=np.logspace(2,-1,n)
    sig=np.ones(n)  # gradient noise sd per mode (sampling)
    g=np.sqrt(snr)*sig*np.sign(rng.normal(size=n))
    w=g**2/lam
    ideal=0.5*w.sum()  # gain at alpha=1 noiseless? gain_i(1)=w-0.5w=0.5w
    res={}
    # sequential rounds: signal shrinks as th approaches th*; model g evolves: g_{t+1}=g_t+lam*d = g_t-alpha*ghat
    for name in ["full","global_oracle","global_cap","permode_oracle","permode_plugin","permode_plugin_cap"]:
        gt=g.copy(); total=0.0
        for t in range(rounds):
            ghat=gt+rng.normal(size=n)*sig
            lamhat=lam*np.exp(rng.normal(size=n)*curv_noise) if curv_noise else lam
            snr_t=gt**2/sig**2
            if name=="full": alpha=np.ones(n)
            elif name=="global_oracle":
                wt=gt**2/lam; a=wt.sum()/np.sum(wt*(1+1/np.maximum(snr_t,1e-12))); alpha=np.full(n,min(a,1.0))
            elif name=="global_cap":
                alpha=np.ones(n)  # cap applied below to full step
            elif name=="permode_oracle": alpha=snr_t/(1+snr_t)
            else: alpha=np.maximum(ghat**2-sig**2,0)/np.maximum(ghat**2,1e-300)
            d=-alpha*ghat/lamhat
            if cap is not None and name in ("global_cap","permode_plugin_cap"):
                norm=np.sqrt(np.sum(lam*d**2))  # energy-norm trust region
                R=cap*np.sqrt(np.sum(gt**2/lam))
                if norm>R: d*=R/norm
            # true gain: -(g.d + 0.5 lam d^2)
            total+= -np.sum(gt*d+0.5*lam*d**2)
            gt=gt+lam*d
        res[name]=total/ideal
    return res

out={}
for regime in ["early","mixed","late"]:
    for rounds in [1,10]:
        for cap in [None,0.5]:
            keys=None; acc=None; T=4000
            for _ in range(T):
                r=trial(regime=regime,rounds=rounds,cap=cap)
                if acc is None: keys=list(r); acc={k:[] for k in keys}
                for k in keys: acc[k].append(r[k])
            out[f"{regime}_r{rounds}_cap{cap}"]={k:[float(np.mean(v)),float(np.std(v)/np.sqrt(T))] for k,v in acc.items()}
            print(regime,rounds,cap,{k:round(float(np.mean(v)),4) for k,v in acc.items()})
# curvature noise
for cn in [0.3,0.7]:
    acc={}; T=4000
    for _ in range(T):
        r=trial(regime="mixed",rounds=1,curv_noise=cn)
        for k,v in r.items(): acc.setdefault(k,[]).append(v)
    out[f"mixed_curvnoise{cn}"]={k:[float(np.mean(v)),float(np.std(v)/np.sqrt(T))] for k,v in acc.items()}
    print("curv",cn,{k:round(float(np.mean(v)),4) for k,v in acc.items()})
json.dump(out,open("/home/hatch/workspace/qmbl-o45-mode-constraint/results.json","w"),indent=1)
