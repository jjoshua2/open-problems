import bcc27 as b, numpy as np
C=b.Cell(30); P=b.init(C)
rng=np.random.default_rng(5)
z=np.load('packaged/bcc27_rs30_it14.npz')
for k in P: P[k]=np.array(z[k],float)
P['fv']=0.05*rng.normal(size=P['fv'].shape); P['ft']=0.05*rng.normal(size=P['ft'].shape); P['fs']=0.02*rng.normal(size=P['fs'].shape); P['f0']=np.array(0.1)
P['rs']=30.
np.savez('phys/test_smooth_3body.npz', **P)
print({k:np.shape(v) for k,v in P.items()})
