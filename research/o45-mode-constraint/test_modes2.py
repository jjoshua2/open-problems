import numpy as np, json
rng=np.random.default_rng(7)
def trial(regime,rounds):
    n=40; lam=np.logspace(2,-2,n); sig=np.sqrt(lam)
    snr=np.concatenate([np.full(5,100.),np.full(10,4.),np.full(25,0.25)]) if regime=="early" else np.logspace(2,-1,n) if regime=="mixed" else np.full(n,1.)
    g=np.sqrt(snr)*sig*np.sign(rng.normal(size=n)); ideal=0.5*np.sum(g**2/lam); res={}
    for name in ["global_oracle","permode_oracle","plugin_same","plugin_split","plugin_split_cap","global_split"]:
        gt=g.copy(); tot=0
        for t in range(rounds):
            # split halves: each noise sd sqrt2
            g1=gt+rng.normal(size=n)*sig*np.sqrt(2); g2=gt+rng.normal(size=n)*sig*np.sqrt(2)
            ghat=(g1+g2)/2
            if name=="global_oracle":
                wt=gt**2/lam; snr_t=gt**2/sig**2; a=wt.sum()/np.sum(wt*(1+1/np.maximum(snr_t,1e-9))); alpha=np.full(n,min(a,1)); step_g=ghat
            elif name=="permode_oracle": alpha=gt**2/(gt**2+sig**2); step_g=ghat
            elif name=="plugin_same": alpha=np.maximum(ghat**2-sig**2,0)/np.maximum(ghat**2,1e-9); step_g=ghat
            elif name=="global_split":
                # estimate global a from g1, apply to g2 (noise var2)
                w1=np.maximum(g1**2-2*sig**2,0)/lam; a=w1.sum()/np.sum((np.maximum(g1**2-2*sig**2,0)+2*sig**2)/lam) if w1.sum()>0 else 0
                alpha=np.full(n,min(a,1)); step_g=g2
            else:
                alpha=np.maximum(g1**2-2*sig**2,0)/np.maximum(g1**2,1e-9); step_g=g2
            d=-alpha*step_g/lam
            if name=="plugin_split_cap":
                norm=np.sqrt(np.sum(lam*d**2)); R=0.5*np.sqrt(np.sum(gt**2/lam))
                if norm>R: d*=R/norm
            tot+=-np.sum(gt*d+0.5*lam*d**2); gt=gt+lam*d
        res[name]=tot/ideal
    return res
out={}
for regime in ["early","mixed","late"]:
 for rounds in [1,10]:
    acc={}
    for _ in range(2000):
        r=trial(regime,rounds)
        for k,v in r.items(): acc.setdefault(k,[]).append(v)
    out[f"{regime}_r{rounds}"]={k:[float(np.mean(v)),float(np.std(v)/np.sqrt(len(v)))] for k,v in acc.items()}
    print(regime,rounds,{k:round(float(np.mean(v)),4) for k,v in acc.items()})
json.dump(out,open("/home/hatch/workspace/qmbl-o45-mode-constraint/results2.json","w"),indent=1)
