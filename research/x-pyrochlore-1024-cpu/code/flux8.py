import numpy as np, itertools
from flux4 import system
from fluxsolve import geometry, faces
from flux2 import color

def solve_mod(ext, fu, fd):
    N, b, A, y, col = system(ext, fu, fd)
    # faces are grouped 4 per tetrahedron in order
    y2 = y.copy()
    for k in range(len(y)//4):
        s = y2[4*k:4*k+4].sum()
        # shift first face by -2pi * round(s/2pi)
        y2[4*k] -= 2*np.pi*np.round(s/(2*np.pi))
    phi, *_ = np.linalg.lstsq(A, y2, rcond=None)
    r = np.angle(np.exp(1j*(A@phi - y)))
    return N, b, phi, np.max(np.abs(r))

if __name__ == '__main__':
    for ext in [(1,1,1),(2,2,2),(3,3,3),(4,4,4)]:
        for name,fu,fd in [('uniform',np.pi/2,np.pi/2),('staggered',np.pi/2,-np.pi/2)]:
            N,b,phi,err = solve_mod(ext,fu,fd)
            print(ext, name, 'mod err', err, flush=True)
