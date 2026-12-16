# SPDX-License-Identifier: Apache-2.0
"""Alternative evaluation of finite differences without subtracting large energy terms."""
import collective as cm
import numpy as np
from base import _g_shells
from replay import read
from density_path import mat

def verify(name):
    k,_,_,delta=cm.pj.vectors(name)
    n,r,_,_=cm.box(k)
    q=cm.pj.sr.wave(n)
    S,h,_,P,Q=cm.fields_q(q,r,cm.pj.sr.ideal(k))
    v=1/S
    wt=np.array([len(x)/2 for x in _g_shells(1.,8)])*(1e6/n)*(q/r)**2
    pred=read('mode_comparison')[name]['model']
    for tag,A in cm.amps(h,P,Q).items():
        for mode,offset in [('harmonic',0.),('centered',.5)]:
            kernel=[]
            for depth,amp in [(4,.5),(8,.5),(4,1.),(8,1.)]:
                l=(1+h/8)**(-2*depth)
                z=1+l*(v-1-2*(amp*A+offset*n*delta))
                other=z+2*l*n*delta
                kernel.append(-l*n*delta/2*(1-v*v/(z*other)))
            np.testing.assert_allclose(mat@kernel@wt,pred[tag][mode],atol=1.e-9,rtol=0.)
