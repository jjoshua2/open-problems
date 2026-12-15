# SPDX-License-Identifier: Apache-2.0
"""Export a Coulomb action repeat atop the frozen compact adapter."""
from pathlib import Path
import shutil
import sys
import numpy as np
from laws import L,tau,par,out
from grid import G,w

def export(n,m):
    folder=out/f'coulomb{m}_{n}'
    folder.mkdir(exist_ok=True)
    src=Path('path/full5')
    code=(src/'state.py').read_text()
    header,tail=code.split('# Repeat the compact field with separate pair and squared-field rates.')
    body=tail[tail.index('def drift('):]
    new=f'''# Extra step. Coordinates are fractions of the box length.
MOTION={(par[:6]/5).tolist()}
STEPS={n}
TIME={tau}
LENGTH={L}
WIDTH={m}
def interaction(x):
    x=x.reshape(26,2)
    i,k=np.triu_indices(26,1)
    d=x[i]-x[k]
    d=d-j.round(d)
    shifts=j.asarray({[(i,k) for i in range(-2,3) for k in range(-2,3)]})
    r=j.linalg.norm(d[:,None,:]+shifts[None,:,:],axis=2)
    erfc=jax.scipy.special.erfc
    short=j.sum(erfc(3.5*r)/r)
    r0=j.linalg.norm(d,axis=1)
    short-=j.sum(erfc(r0*LENGTH/(WIDTH*j.sqrt(TIME)))/r0)
    phase=x@j.asarray({G.tolist()}).T
    rho2=j.sum(j.cos(phase),axis=0)**2+j.sum(j.sin(phase),axis=0)**2
    long=(rho2-26.)@j.asarray({w.tolist()})
    return (short+long)/LENGTH

def angular(x):
    D=5.*(j.asarray(MOTION)@fields6(x)[1])
    return -(STEPS/5.)*(TIME*interaction(x)+LENGTH**2/(2*TIME)*(D@D))

'''
    (folder/'state.py').write_text(header+new+body)
    for f in src.glob('scaled_*.npz'):shutil.copyfile(f,folder/f.name)
    return folder

if __name__=='__main__':
    for k in sys.argv[1:]:
        m,n=map(int,k.split('_'))
        print(export(n,m))
