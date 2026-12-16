# SPDX-License-Identifier: Apache-2.0
"""Numba wavefunction reference for the independent CLI parity gate."""
from cases import key_for
import os,sys,numpy as np
from pathlib import Path
label=sys.argv[1]
base=key_for(label)
os.environ['HEG_INSTANCE']=f'instances/{base}.json'
import heg2d_sjb as e
folder=Path('models')/label
u,c,p=e.from_patunz(np.load(folder/'params.npz'))
x=np.load('metrics/'+label+'.npz')['x']
ref=[]
for r in x:
    sign,v=e.logpsi(r.reshape(e.N,2),u,c,p)
    ref.append(v+1j*np.pi*(sign<0))
np.savez(folder/'configs.npz',x=x*e.L,logpsi=ref)
