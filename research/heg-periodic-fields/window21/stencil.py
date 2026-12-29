# SPDX-License-Identifier: Apache-2.0
"""Retain the failed FD check and recover reference inputs for independent AD.

A training arm which stops on the last-stencil threshold has no reference
npz yet. Re-evaluate exactly the points described by the original receipt.
This never changes the original receipt or threshold.
"""
import sys
import numpy as np
from control import OUT,Parent,points,RS,eq
from base21 import read,sha


def recover(key):
    s=Parent(key)
    receipt=read(OUT/(key+'check.json'))
    x=points('pilot1')
    z,e,t=s.evaluate(x)
    eq(e,receipt['energy'])
    eq(t,receipt['kinetic'])
    assert s.ids==receipt['ids'] and s.ids==read(OUT/(key+'train.json'))['ids']
    f=OUT/(key+'ref.npz')
    assert not f.exists()
    np.savez(f,x=RS*x.reshape(len(x),-1),logpsi=z[:,0]+1j*np.pi*(z[:,1]<0),
             grad=z[:,5:]/RS,T=t)
    print(key,'Use point.py on the reference before continuing.',sha(f))


if __name__=='__main__':
    recover(sys.argv[1])
