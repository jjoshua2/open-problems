# SPDX-License-Identifier: Apache-2.0
"""Square of the Fourier transform of the displacement kernel."""
from first_train import *
from scipy.special import j1
def displacement(c):
    x,w=np.polynomial.legendre.leggauss(128)
    t=(x+1)/2
    eta=np.polynomial.polynomial.polyval(t,c.T).mean(0)*(t-1)**3
    return (np.pi/8*eta*t*t*w)@j1(np.pi*t[:,None]*np.sqrt(d))
def balanced(tag,seed=881):
    a=setup('plasma',seed)
    v=displacement(a[1])
    a[2][:8]-=26*a[-1]*v**2
    if tag=='shift':a[2][:8]+=1/52
    return a
if __name__=='__main__':
    x=points()[::6]
    for key in ['pure','shift']:
        p=balanced(key)
        print(key,pressure(p,x),p[2][:8]-initial('prior')[2][:8],np.std(logs(x,p)-logs(x,initial('prior'))))
def train_balanced():
    import first_train
    original=first_train.setup
    try:
        first_train.setup=balanced
        for key in ['pure','shift']:train(key)
    finally:first_train.setup=original
