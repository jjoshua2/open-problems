import numpy as np, sys
sys.path.insert(0,'.')
from ewald import *
from scipy.special import erfc
rng=np.random.default_rng(3)
y=rng.uniform(0,L,(14,3))
# brute force: long real-space sum with many images approximates? no.
# check structure factor: sum over all G of |rho|^2
ph=y@KV.T
print(BG, np.sum(WV*(np.cos(ph).sum(0)**2+np.sin(ph).sum(0)**2)), N*WV.sum(), len(WV))
# real part
v=BG
for i in range(N):
    for j in range(i+1):
        d=y[i]-y[j]; d=d-L*np.rint(d/L)
        q=((d+IMG)**2).sum(1); ok=(q>0)&(q<(1.9*L)**2); t=np.sqrt(q[ok])
        v+=(0.5 if i==j else 1.)*np.sum(erfc(ALPHA*t)/t)
print('real',v)
