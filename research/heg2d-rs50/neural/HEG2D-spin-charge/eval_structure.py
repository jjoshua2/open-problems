# SPDX-License-Identifier: Apache-2.0
"""Evaluate amplitudes constrained by the measured charge structure factor."""
import eval_power as ep
import numpy as np
def read():
    m=dict(np.load(ep.root/'structure.npz'))
    del m['S']
    return m
if __name__=='__main__':
    ep.models=read
    ep.groups=[['gauss'],['div'],['replace','corrected'],['excess']]
    ep.run(ep.hold+ep.test+ep.earlier,prefix='rule')
