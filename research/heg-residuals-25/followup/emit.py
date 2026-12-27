"""Compile a learned periodic multiplier into a stand-alone, isolated JAX state."""
from pathlib import Path
import json
import numpy as np
import basis2 as basis

def compile_terms(model):
    # Fold the repeated-particle subtractions of all triples into the power weights.
    a = np.array(model['coef'])
    w = basis.A @ a[:len(basis.P)] / basis.N
    const = -model['center']
    tri, scale = [], []
    for ap,key,(ix,_) in zip(a[len(basis.P):],basis.TRIPLES,basis.COORDS):
        if ap==0:
            continue
        weight = ap/(len(ix)*basis.N**1.5)
        const += 2*basis.N*weight*len(ix)
        np.add.at(w,ix.ravel()%len(basis.Q),-weight)
        tri.extend(basis.TRI[key].tolist())
        scale.extend([float(weight)]*len(ix))
    weights = np.zeros((13,13))
    for (i,j),value in zip(basis.Q,w):
        if i and j:
            other = basis.LOOKUP[(i,-j)]
            np.testing.assert_allclose(value,w[other],rtol=0,atol=1e-16)
        weights[i,abs(j)] += value
    return float(const),weights.tolist(),tri,scale


def emit(name, target, model=None):
    base = Path('harmonics.py').read_text().split('# Fixed-node experiment')[0]
    if model is None:
        model = json.loads(Path('followup/models.json').read_text())['models'][name]
    constant, w, tri, scale = compile_terms(model)
    rows = ',\n    '.join(map(str,w))
    triples = ',\n    '.join(map(str,tri))
    source = f'''
# Frozen {name} correction. The original parameter file is unchanged.
# Real Fourier moments on the nonnegative quadrant suffice for both y signs.
WEIGHTS = [
    {rows}
]
TRIPLES = [
    {triples}
]
SCALES = {scale}


def correction(x):
    phase = x.reshape(-1,21,2)*(2*np.pi/(40*np.sqrt(21*np.pi)))
    arg = phase[...,None]*jnp.arange(13)
    basis = jnp.concatenate((jnp.cos(arg),jnp.sin(arg)),axis=-1)
    moments = basis[:,:,0,:].swapaxes(1,2) @ basis[:,:,1,:]
    blocks = moments.reshape(-1,2,13,2,13)
    # Averaging |rho(i,j)|² and |rho(i,-j)|² cancels all cross terms.
    power = (blocks*blocks).sum(axis=(1,3))
    u = {constant!r} + (power*jnp.asarray(WEIGHTS)).sum(axis=(1,2))
    h = np.array(TRIPLES)
    i,j = np.abs(h[...,0]),np.abs(h[...,1])
    sx,sy = np.sign(h[...,0]),np.sign(h[...,1])
    re = moments[:,i,j] - sx*sy*moments[:,i+13,j+13]
    im = sx*moments[:,i+13,j] + sy*moments[:,i,j+13]
    rr = re[:,:,0]*re[:,:,1] - im[:,:,0]*im[:,:,1]
    ri = re[:,:,0]*im[:,:,1] + im[:,:,0]*re[:,:,1]
    return jnp.tanh(u + (rr*re[:,:,2]-ri*im[:,:,2]) @ jnp.asarray(SCALES))


def build(instance):
    if instance["instance_id"] != "HEG2D/square_21_P_21_0_40":
        raise ValueError("expected the polarized 21-electron square at rs=40")
    parent = base_build(instance)
    def apply(params,x):
        sign, logabs = parent(params,x)
        return sign, logabs + correction(x)
    return apply
'''
    Path(target).write_text(base.rstrip()+'\n\n'+source)


if __name__=='__main__':
    emit('primary','followup/square.py')
