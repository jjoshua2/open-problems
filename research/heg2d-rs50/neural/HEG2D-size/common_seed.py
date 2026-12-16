# SPDX-License-Identifier: Apache-2.0
"""One balanced input for both polarizations. Test fixed particle number and spin extrapolation."""
from size_rule import *
from draw_size import sample
from size_eval import run,measure,controls
import sys
pol,bal=cells
source26=source(bal)
def single(k):
    p=load_source(bal)
    ns,r,up,L=box(source26)
    n=box(k)[0]
    assert n>=ns
    q0,q=wave(ns),wave(n)
    ratio=(hankel(bal,q0)+ns*np.pad(p['p'],(0,4))/2)/rpa_charge(source26)
    # Only the parallel radial channel survives in a polarized determinant.
    z,w=leggauss(96)
    x=(z+1)/2
    H=L/2
    a=p['u_par']
    u=(H*(x-1))**3*np.polynomial.polynomial.polyval(H*x,np.insert(a,1,(3*H*H*a[0]-1/3)/H**3))
    par=(H/r)**2*(j0(np.outer(q,H*x/r))@(w*x*u))
    avg=hankel(bal,q)
    radial=par if box(k)[2]==n else avg
    target=rpa_charge(k)*np.interp(q,q0,ratio)
    modes={'charge':2*(target-radial)/n,'carry_spin':2*(target-avg)/n}
    p['cutoff']=np.array(H)
    p['p']=modes['charge']
    return p,modes

def state(k):return Path('common',k+'_model.npz')
def setup():
    Path('common').mkdir(exist_ok=True)
    for k in cells:
        p,_=single(k)
        if k==bal:
            for j,a in checkpoint(k).items():np.testing.assert_allclose(a,p[j],rtol=0,atol=1e-14)
        np.savez(state(k),**p)
        print(k,p['p'])
if __name__=='__main__':
    arg=sys.argv[1]
    if arg=='setup':setup()
    elif arg=='report':
        save('common.json',{k:run(k,'common',state(k)) for k in cells})
        save('spin_control.json',controls(pol,single(pol)[1],'common',state(pol)))
    elif arg=='check':
        from size_checks import checks
        save('common_checks.json',{k:checks(k,state(k),'common',single(k)[1]) for k in cells})
    else:
        sample(arg,1761100+cells.index(arg)*100,'common',state(arg))
