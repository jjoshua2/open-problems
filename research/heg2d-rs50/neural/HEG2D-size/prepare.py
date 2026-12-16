# SPDX-License-Identifier: Apache-2.0
"""Rebuild numerical kernels from the unchanged sibling sources. No editing upstream."""
from pathlib import Path

def extract(text,start,stop):
    i=text.index(start)
    return text[i:text.index(stop,i+len(start))].rstrip()+'\n\n'

def replace(s,a,b):
    assert s.count(a)==1,a
    return s.replace(a,b)

def generate():
    root=Path('../HEG2D-expansion')
    h=(root/'heg2d_sjb.py').read_text()
    j=(root/'nj.py').read_text()
    g="""# Generated from HEG2D-expansion (Apache-2.0)
from heg2d_sjb import *
from numba import njit
import numpy as np
"""
    log=extract(h,'def logpsi(', '\n@njit')
    kinetic=extract(j,'def kinetic_with_grad(', '\n@njit')
    log=replace(log,'def logpsi(x, uc, ec, p):','def logpsi(x, uc, ec, p, ratio=1., patch=0.):')
    log=replace(log,'t = 2 * np.sqrt','t = 2 * ratio * np.sqrt')
    log=replace(log,'J += u','''J += u
            if s == 0 and patch > 0.:
                a = patch * 2 * ratio * RS / L
                e -= (3*ec[s,0]-ec[s,1]) * t * max(1-t/a,0.)**3''')
    kinetic=replace(kinetic,'def kinetic_with_grad(x, u, c, p):','def kinetic_with_grad(x, u, c, p, ratio=1., patch=0.):')
    kinetic=replace(kinetic,'t = 2 * r','t = 2 * ratio * r')
    kinetic=replace(kinetic,'eta, ep, epp = poly_d(c[s], t)','''eta, ep, epp = poly_d(c[s], t)
            if s == 0 and patch > 0.:
                a = patch * 2 * ratio * RS / L
                z = max(1-t/a,0.)
                slope = 3*c[s,0]-c[s,1]
                eta -= slope*t*z**3
                ep -= 2*slope*(z**3-3*t*z*z/a)
                epp -= 4*slope*(-6*z*z/a+6*t*z/a**2)
            ep *= ratio; epp *= ratio**2; up *= ratio; upp *= ratio**2''')
    g+='@njit\n'+log+'@njit\n'+kinetic
    u=h[h.index('def from_patunz('):].split('\n\n\n')[0]
    u=replace(u,'Lc = L / 2',"Lc = float(z['cutoff']) if 'cutoff' in z else L/2")
    g+=u+'\n'
    draw=extract((root/'sample.py').read_text(),'def draw(', "if __name__")
    draw=replace(draw,'initial,u,c,p,n','initial,u,c,p,n,ratio')
    g+='@njit(parallel=True)\n'+draw.replace(',u,c,p)',',u,c,p,ratio)')
    Path('_sampler.py').write_text(g)
    jax=Path('../HEG2D-hierarchy/state_capped.py').read_text().split('def build_neural')[0]
    jax=replace(jax,'Lc = L / 2.0',"Lc = float(instance.get('cutoff',L/2))")
    Path('_state.py').write_text(jax)

if __name__=='__main__':generate()
