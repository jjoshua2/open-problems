# SPDX-License-Identifier: Apache-2.0
"""Rebuild the width analysis before activating the separate rs=8 lock."""
import numpy as np
from replay import read
from replay_wave import same,checks
import wave_exponent, wave_width, wave_eight as ex

def verify():
    same(wave_exponent.study(),read('wave_exponent'))
    same(wave_width.study(),read('wave_width'))
    ex.activate()
    inst,p,_=ex.wf.trial(ex.k)
    same(inst,read('instances/'+ex.k))
    same(p,dict(np.load(ex.wf.file(ex.k))))
    same(ex.forecast(),read('predicted08'))
    ex.mb.check(ex.name)
    obs=ex.report()
    same(obs,read('wave_results/'+ex.name))
    checks(read('wave_results/'+ex.name+'_validation'))
    print('Finite-shell derivatives, width controls, radius 8 forecast and outcomes verified.')
if __name__=='__main__':verify()
