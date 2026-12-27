import numpy as np, pair
c=pair.dirac(2,2,1,-1)
x=c.start(16,1)
x,o,a,xs=c.run(x,pair.HOST,3,200,200,2,0,mode=0)
print('E/N', o[...,0].mean()/c.N, 'acc', a.mean())
# compare probe EL with ratio definition on sampled configs
X=xs.reshape(-1,c.N)[:20]
o2,r,e=c.probe(X,pair.HOST)
print(o2[:,2])
