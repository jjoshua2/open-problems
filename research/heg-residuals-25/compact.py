"""Pack all 22 independent reciprocal vectors in the square correction into one projection."""
from pathlib import Path
import numpy as np
import json
s = json.loads(Path('closure-frozen.json').read_text())
grid = np.array([(i,j) for i in range(-5,6) for j in range(-5,6) if (i,j)>(0,0)])
norm = (grid*grid).sum(1)
stars = [grid[norm==m] for m in [16,18,20,25,26,29]]
q = np.vstack(stars)
lookup = {tuple(g):j for j,g in enumerate(q)}
a = s['coefficients']
weights = np.concatenate([np.full(len(v),w/21/len(v)) for v,w in zip(stars,a)])
tri = np.array(s['triangles'])
phase_sign = np.array([[1 if tuple(v) in lookup else -1 for v in h] for h in tri])
indices = np.array([[lookup[tuple(v)] for v in h] for h in tri*phase_sign[...,None]])
triple = a[-1]/21**1.5/len(tri)
constant = -s['center'] + 42*triple*len(tri)
np.add.at(weights,indices.ravel(),-triple)
source = Path("candidate.py").read_text().split('def correction(x):')[0]+f'''def correction(x):
    # All Fourier powers and the closed triples use these same 22 half-star modes.
    k = jnp.asarray({q.tolist()})*(2*np.pi/(40*np.sqrt(21*np.pi)))
    ph = x.reshape(-1,21,2) @ k.T
    re, im = jnp.cos(ph).sum(1), jnp.sin(ph).sum(1)
    # Include all repeated-particle subtractions in the quadratic coefficients.
    a = jnp.asarray({weights.tolist()})
    t = {constant!r} + (re*re+im*im) @ a
    h = jnp.asarray({indices.tolist()})
    u = re[:,h]
    v = im[:,h]*jnp.asarray({phase_sign.tolist()})
    b = ((u[:,:,0]*u[:,:,1]-v[:,:,0]*v[:,:,1])*u[:,:,2]
         -(u[:,:,0]*v[:,:,1]+v[:,:,0]*u[:,:,1])*v[:,:,2])
    return jnp.tanh(t+{triple!r}*b.sum(1))


def build(instance):''' + Path("candidate.py").read_text().split('def build(instance):')[-1]
Path("compact_candidate.py").write_text(source)
sx = ', '.join(map(str,map(int,q[:,0])))
sy = ', '.join(map(str,map(int,abs(q[:,1]))))
flip = ', '.join(map(str,map(int,np.where(q[:,1]<0,-1,1))))
variant = source[:source.index('    k = jnp.asarray')] + f'''    phase = x.reshape(-1,21,2)*(2*np.pi/(40*np.sqrt(21*np.pi)))
    a = jnp.cos(phase) + 1j*jnp.sin(phase)
    b = a*a
    c = b*a
    powers = jnp.stack((jnp.ones_like(a),a,b,c,b*b,b*c),-1)
    xx = powers[:,:,0,jnp.array([{sx}])]
    yy = powers[:,:,1,jnp.array([{sy}])]
    rho = (xx*(yy.real + 1j*yy.imag*jnp.array([{flip}]))).sum(1)
    re,im = rho.real,rho.imag
''' + source[source.index('    # Include all repeated'):]
Path("harmonics.py").write_text(variant)
