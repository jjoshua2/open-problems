import numpy as np, pair
c=pair.dirac(20,20)
z=np.load('../prior/second/d1long_L20_t0.2_seed11.npz')
X=z['xs'].reshape(-1,1200)[::20][:16].astype(np.int32)
m=-514.6324179808835
for p in (2.0, -60.0, -36.0, 0.0):
    o,r,e=c.probe(X, np.array([0.2,m,504.78,p]))
    print('p',p,'F', np.round(o[:,3],4), 'EL', np.round(o[:,2],2))
