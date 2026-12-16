# SPDX-License-Identifier: Apache-2.0
"""Wavefunction reference at forward images of eight bare configurations."""
from common import fields,features,seedpar
import numpy as np
from pathlib import Path
path=Path('models/58_P_29_29_30')
base=np.load(path/'configs.npz')
L=30*np.sqrt(58*np.pi)
x=(base['x']/L).copy().reshape(-1,58,2)
for i in range(8):
    f,b,g,H,_=fields(x,np.zeros_like(base['x']),58/26)
    if i==0:
        F,_=features(f,b,g,H,58/26,np.sqrt(30/50))
        ref=base['logpsi']+F@seedpar
    x+=g.reshape(x.shape)/8
np.savez(path/'layer_configs.npz',x=x.reshape(-1,116)*L,logpsi=ref)
