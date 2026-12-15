# SPDX-License-Identifier: Apache-2.0
"""Learn one amplitude scale at fixed real-space geometry, using training seeds exclusively."""
from gaussian_multi import *
from scipy.optimize import minimize_scalar
def sample(s):
    row=data(s)
    z=np.concatenate([trajectory(block(row,slice(i,i+100))) for i in range(0,9600,100)])
    np.savez_compressed(root/f'trainGauss{s}.npz',**{k:z[:,j].reshape(24,400,2) for j,k in enumerate(names) if k in ('gauss','soft','strong')})
if __name__=='__main__':
    with ProcessPoolExecutor(3) as pool:list(pool.map(sample,trainids))
    from tune_replay import estimate
    estimate()
