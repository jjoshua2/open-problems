"""Test the fused ratio and local-energy evaluation against archived and independent calls."""
import numpy as np
from sampler import State,load
from bridge_measure import Bridge
from inverse_data import base,ratios

for ly in (16,32):
    st=Bridge(load(ly))
    d=np.load(f'{ly}_{1619 if ly==16 else 1613}_fresh.npz')
    X=d['X'][7,:4]
    x=d['x'][7,:4]
    z=st.orbit(X)
    q=ratios(base(ly),X,x)
    single=np.array([st.val(v) for v in X])
    errors=[abs(z[...,:3]-x).max(),abs(z[...,3]-q).max(),abs(single-z[:,0]).max()]
    print('fused',ly,'archive, ratio and single-row errors',*map(float,errors),flush=True)
    assert max(errors)<1.e-8
