# SPDX-License-Identifier: Apache-2.0
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np,json
from scipy.special import softmax
root=Path('order')
seeds=[644611,644612,644371,644372,644491,644492]
waves=np.array([(i,j) for i in range(11) for j in range(-10,11) if (i or j>0) and i*i+j*j<=100])
orbits=np.sort(abs(waves),1)[:,::-1]
keys=np.unique(orbits,axis=0)
def project(x):
    # Separable recurrence for Fourier components in the physical coordinates.
    z=np.exp(2j*np.pi*x[:,:,:,None]*np.arange(-10,11))
    return (z[:,:,0,10+waves[:,0]]*z[:,:,1,10+waves[:,1]]).sum(1)/np.sqrt(26)
def prep(s):
    row=np.load(root/f'phys{s}.npz')
    x=row['x']
    rho=np.vstack([project(z) for z in np.array_split(x,80)])
    p=abs(rho)**2
    avg=np.stack([p[:,np.all(orbits==k,axis=1)].mean(1) for k in keys],1)
    q=softmax(row['log'])
    np.savez(root/f'wave{s}.npz',rho=rho)
    return q@avg
if __name__=='__main__':
    with ProcessPoolExecutor(5) as pool:
        a=np.stack(list(pool.map(prep,seeds)))
    for i in a.mean(0).argsort()[::-1][:12]:print(keys[i],a[:,i].round(3),round(a[:,i].mean(),3))
