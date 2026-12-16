# SPDX-License-Identifier: Apache-2.0
"""Central-difference test of the finite-sample M,A,I,G transfer derivatives."""
from path_derivative import *
import forecast_new as fw
from coupling import contrasts

def check(k):
    n,r,up,L=box(k)
    assert r==15
    raw=raw_data(k)['rows'][:8,:4].copy().reshape(32,-1)
    fn=tangent.directions
    try:
        tangent.directions=dirs
        z=tangent.batch(k,raw,True).reshape(8,4,4,-1)
        deriv=vector(z)[7:19].reshape(3,4)
    finally:
        tangent.directions=fn

    def eval_at(h,carrier_fn):
        t=np.exp(h)
        q=np.sqrt(t)
        def change0(x,key):
            return tuple((q-1)*(a+b)+(t-q)*c for a,b,c in zip(
                radial_j(x,key),planes(x,key),carrier_fn(x,key)))
        box0,shift0=fw.box,fw.shift
        try:
            fw.box=lambda key:(n,r*t,up,L*t)
            fw.shift=change0
            a=fw.batch(k,raw,True).reshape(8,4,8,2)
        finally:
            fw.box,fw.shift=box0,shift0
        d=contrasts([stats(a[:,:,i]) for i in range(1,5)])
        return np.array([d[j][0] for j in labels])
    h=.0001
    fd=np.array([(eval_at(h,f)-eval_at(-h,f))/(2*h) for f in [contact,negative,compact]])
    err=abs(fd-deriv).max()
    print(k,'derivative max error',err)
    np.testing.assert_allclose(fd,deriv,rtol=1e-5,atol=.0002)
    return err

if __name__=='__main__':
    for key in development[:2]:check(key)
