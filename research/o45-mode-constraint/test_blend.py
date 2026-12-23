import numpy as np, json
rng=np.random.default_rng(11)
def run(regime):
 n=40; lam=np.logspace(2,-2,n); sig=np.sqrt(lam); out={k:[] for k in ["global","plugin","blend_adaptive","oracle_permode"]}
 snr=np.concatenate([np.full(5,100.),np.full(10,4.),np.full(25,0.25)]) if regime=="early" else np.logspace(2,-1,n) if regime=="mixed" else np.full(n,1.)
 betas=[]
 for _ in range(4000):
  g=np.sqrt(snr)*sig*np.sign(rng.normal(size=n)); ideal=0.5*np.sum(g**2/lam)
  ghat=g+rng.normal(size=n)*sig
  wi=np.maximum(ghat**2-sig**2,0)/lam; a_glob=wi.sum()/np.sum(wi+sig**2/lam)
  a_plug=np.maximum(ghat**2-sig**2,0)/np.maximum(ghat**2,1e-9)
  x=ghat**2/sig**2; snr_hat=np.maximum(x-1,0)
  var_obs=np.var(x); var_noise=np.mean(2*(1+2*snr_hat))
  beta=float(np.clip(1-var_noise/max(var_obs,1e-9),0,1)); betas.append(beta)
  alphas={"global":np.full(n,a_glob),"plugin":a_plug,"blend_adaptive":(1-beta)*a_glob+beta*a_plug,"oracle_permode":snr/(1+snr)}
  for k,alpha in alphas.items():
   d=-alpha*ghat/lam; out[k].append(-np.sum(g*d+0.5*lam*d**2)/ideal)
 print(regime,"beta",round(float(np.mean(betas)),3),{k:round(float(np.mean(v)),4) for k,v in out.items()})
 return {"beta":float(np.mean(betas)),**{k:[float(np.mean(v)),float(np.std(v)/np.sqrt(len(v)))] for k,v in out.items()}}
res={r:run(r) for r in ["early","mixed","late"]}
json.dump(res,open("/home/hatch/workspace/qmbl-o45-mode-constraint/results_blend.json","w"),indent=1)
