import sys, time, json, numpy as np, pair
L=int(sys.argv[1]); fn=sys.argv[2]
t0=time.time()
c=pair.dirac(L,L)
x=np.load(fn)
x,o,a,xs=c.run(x,pair.HOST,21,10,20,2,0,mode=0)
m=float(o[...,0].mean()); q=1.5*float(np.median(o[...,1]))
print(L, fn, 'host', pair.mean_se(o[...,0]/c.N), 'm', m, 'q', q, 'chains', len(x), time.time()-t0, flush=True)
json.dump(dict(m=m,q=q,w=0.0,k=1e9), open(f'scan{L}.json','w'), indent=1)
np.savez(f'host{L}.npz', x=x, xs=xs)
