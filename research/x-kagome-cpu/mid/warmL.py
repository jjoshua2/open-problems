import sys, time, numpy as np, pair, kagome_start
L=int(sys.argv[1]); C=int(sys.argv[2]); seed=int(sys.argv[3])
t0=time.time()
c,x=kagome_start.warm(L,L,C,seed)
np.save(f'start{L}_s{seed}.npy', x)
x2,o,a,xs=c.run(x,pair.HOST,5+seed,6,10,2,0,mode=0)
m,s=pair.mean_se(o[...,0]/c.N)
print(L,'seed',seed,'Dirac',m,s,'acc',a.mean(),'time',time.time()-t0, flush=True)
