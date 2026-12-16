# SPDX-License-Identifier: Apache-2.0
"""Generate the research trial (base or with reciprocal/quarter update) without target pilots."""
from half_spin import transfer_half,construct
from size_checks import build_base,build
from state_capped import _closed_shell
import numpy as np

def generate(n,rs,polarized):
    """Single 26/30_close input. Tested at 29,37 polarized and 42 balanced."""
    if not (isinstance(n,int) and n>=26 and isinstance(rs,int) and 10<=rs<100):
        raise ValueError('requires integer N >=26 and two-digit integer rs')
    if not polarized and n%2:raise ValueError('balanced requires even N')
    up=n if polarized else n//2
    _closed_shell(up,1.)
    k=f'{n}_P_{up}_{n-up}_{rs}'
    inst=dict(instance_id='HEG2D/square_'+k,model='HEG2D',lattice='square',boundary='P',
              n_sites=n,params=dict(rs=rs,N_up=up,N_dn=n-up,twist='Gamma'))
    p=transfer_half(k) if polarized else construct(k)
    assert p['cutoff']<=rs*np.sqrt(n*np.pi)/2+1.e-10
    return inst,p

if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('n',type=int)
    parser.add_argument('rs',type=int)
    parser.add_argument('spin',choices=['polarized','balanced'])
    parser.add_argument('path')
    args=parser.parse_args()
    case,p=generate(args.n,args.rs,args.spin=='polarized')
    np.savez(args.path,**p)
    print(case)
