# SPDX-License-Identifier: Apache-2.0
"""Optimize the nonnegative spectral square and six smooth radial terms."""
from arc_path import *
from scipy.optimize import minimize
from response import matrix
def square(p,x,y):
    return np.array([p,y*y/16,x*x-y*y/16,2*x*y])
def fit(t,j):
    start=vec(j)
    d,h=response(*move(t,start))
    def b(q):
        v=start.copy()
        v[:4]=j/8*square(*q[:3])
        v[4:10]+=q[3:]
        return v
    def obj(x):
        v=b(x)-start
        return d@v+v@h@v+.01*(h.diagonal()[4:10]@v[4:10]**2)
    m=minimize(obj,np.r_[1.5,2/3,11/3,np.zeros(6)],method='L-BFGS-B',
       bounds=[(.25,3.),(0.,1.4),(0.,6.)]+[(-3.,3.)]*6,
       options=dict(ftol=1e-13,gtol=1e-7,maxiter=1000,maxls=60))
    assert m.success,m.message
    return m.x,b(m.x)
def test(steps):
    out={}
    ref=cost(*bank('tilt',16),vec(16))
    for j in steps:
        t=bank('tilt',j)
        q,b=fit(t,j)
        g=compare(ref,cost(*t,b))
        gain=compare(cost(*t,vec(j)),cost(*t,b))
        eig=np.linalg.eigvalsh(matrix(b[:4]*8/j))
        print(j,q.round(3),np.round([*g['value'],*gain['value'],eig[-1],describe(cost(*t,b))['ess']],3),g['admit'])
        out[j]=dict(params=q,b=b,gain=g,relative=gain)
    return out
if __name__=='__main__':save(root/'positive.json',test([12,16,18,20,22,24,28]))
