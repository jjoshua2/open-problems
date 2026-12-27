import time, numpy as np, pair, kagome_start
t0=time.time()
for L in (8,):
    c,x = kagome_start.warm(L,L,16,11)
    np.save(f'start{L}.npy', x)
    x2,o,a,xs=c.run(x,pair.HOST,5,40,80,2,0,mode=0)
    e=o[...,0]/c.N
    m,s=pair.mean_se(e)
    print(L,'Dirac E/N',m,s,'acc',a.mean(),'time',time.time()-t0, 'min log?')
