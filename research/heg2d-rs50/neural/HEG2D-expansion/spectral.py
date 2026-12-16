# SPDX-License-Identifier: Apache-2.0
"""Match the total low-momentum Jastrow instead of transferring two pieces separately."""
from train import *
from scipy.special import j0
def transform(u):
    shell=np.array([1,2,4,5,8,9,10,13])
    t=np.linspace(0,1,4097)
    mat=(np.pi/2)*t*j0(np.pi*np.sqrt(shell[:,None])*t)
    return np.array([np.trapezoid(mat*(t-1)**3*np.polynomial.polynomial.polyval(t,a),t,axis=1) for a in u])
u,c,p=initialize()
src=('u' if ND else 'p')+str(RS)
d=np.load('seeds/'+src+'.npz')
ratio=(58 if ND else 37)/N
f,g=transform(d['uc']),transform(u)
v=d['p']
if ND:
    p[:8]=ratio**.25*(v[:8]+f.mean(0))-g.mean(0)
    p[8:16]=ratio*(v[8:16]+.5*(f[0]-f[1]))-.5*(g[0]-g[1])
else:
    p[:8]=ratio**.25*(v[:8]+v[8:16]+f[0])-g[0]
    p[8:16]=0.
p[16]=0.
export(u,c,p,'params.npz')
