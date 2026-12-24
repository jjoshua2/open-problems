import numpy as np, os
U=1e6/26
starts=['uniform','crystal','compressed']
def rhat(X):
    m,n=X.shape
    if n<2: return np.nan
    W=X.var(1,ddof=1).mean(); B=n*X.mean(1).var(ddof=1)
    return np.sqrt(((n-1)/n*W+B/n)/W)
def sr(Xs):
    Rm=min(X.shape[0] for X in Xs); segs=[]
    for X in Xs:
        X=X[:Rm]; h=Rm//2
        if h<2: return np.nan
        segs += [X[:h].T, X[Rm-h:].T]
    return rhat(np.concatenate(segs))
for burn in (1,2):
  E={}; 
  for s in starts:
    L=[]
    for b in range(burn, 40):
        f=f'pilot_{s}/eblock_{b:03d}_s2.npz'
        if os.path.exists(f):
            z=np.load(f)
            if bool(z['complete']): L.append(z['e'].reshape(-1,16)*U)
    E[s]=np.concatenate(L)
  print('burn blocks', burn, {s: E[s].shape for s in starts})
  cm_all=[]
  for s in starts:
      cm=E[s].mean(0); cm_all.append(cm)
      # record-mean series se with simple block (record) sd
      rm=E[s].mean(1)
      print(f'  {s}: {cm.mean():.2f} +- {cm.std(ddof=1)/4:.2f} (chains) ; record means {np.round(rm,1)} ; rec-sd/sqrt(nrec) {rm.std(ddof=1)/np.sqrt(len(rm)):.2f}; E rhat {sr([E[s]]):.3f}')
  cm=np.concatenate(cm_all); m=cm.mean(); se=cm.std(ddof=1)/np.sqrt(len(cm))
  sm=np.array([c.mean() for c in cm_all]); sse=np.array([c.std(ddof=1)/4 for c in cm_all])
  print(f'  pooled {m:.2f} +- {se:.2f}; start-mean scatter sd {sm.std(ddof=1):.2f}; E rhat all {sr([E[s] for s in starts]):.3f}')
  for ref,es,name in [(-19824.95,1.11,'bridge'),(-19825.06,1.43,'PR15')]:
      d=m-ref; print(f'  diff vs {name}: {d:+.2f} +- {np.sqrt(se**2+es**2):.2f} ({d/np.sqrt(se**2+es**2):+.2f} sigma)')
