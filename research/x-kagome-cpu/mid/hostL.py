import sys, time, json, numpy as np, pair
L=int(sys.argv[1]); seed=int(sys.argv[2]); fn=sys.argv[3]
t0=time.time()
c=pair.dirac(L,L)
x=np.load(fn)
x,o,a,xs=c.run(x,pair.HOST,21+seed,8,16,2,0,mode=0)
m=float(o[...,0].mean()); q=1.5*float(np.median(o[...,1]))
print(L,'seed',seed,'host', pair.mean_se(o[...,0]/c.N), 'm', m, 'q', q, time.time()-t0, flush=True)
json.dump(dict(m=m,q=q), open(f'scan{L}_s{seed}.json','w'))
np.save(f'start{L}_s{seed}.npy', x)
