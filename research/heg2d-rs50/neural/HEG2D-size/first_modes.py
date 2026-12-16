# SPDX-License-Identifier: Apache-2.0
from first_core import *
from scipy.special import j0
d=np.array(nb.SHELLS)
q=np.sqrt(4*np.pi*d/26)
def spectrum(u):
    x,w=np.polynomial.legendre.leggauss(128)
    t=(x+1)/2
    poly=np.polynomial.polynomial.polyval(t,u.T)*(t-1)**3
    return (np.pi/4*poly*t*w)@j0(np.pi*t[:,None]*np.sqrt(d))
def target(r):
    occ=np.vstack([np.zeros((1,2)),nb.K,-nb.K])
    s0=np.array([1-(np.linalg.norm(occ+nb.G[nb.SH==k][0],axis=1)<4*np.pi+1e-7).sum()/13 for k in range(8)])
    return (1/s0-np.sqrt(s0**(-2)+8*r/q**3))/52

def setup(tag,seed=881):
    par=initial(tag,seed)
    if tag in ('plasma','plus'):
        par[2][:8]=target(50)-spectrum(par[0]).mean(0)
        if tag=='plus':par[2][:8]+=initial('gauss')[2][:8]
    return par
def test():
    x=points()[::6]
    base=logs(x,initial('warm'))
    out={}
    for tag in ['warm','zero','gauss','prior','add','plasma','plus']:
        par=setup(tag)
        v=logs(x,par)-base
        out[tag]=dict(pressure=pressure(par,x),std=v.std(),coeff=par[2][:8])
    return out
if __name__=='__main__':
    a=test()
    save('starts',a)
    for k,d in a.items():print(k,d['pressure'],d['std'])
