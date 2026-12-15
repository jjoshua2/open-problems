# SPDX-License-Identifier: Apache-2.0
"""Standalone JAX inverse for the new three-step 17-orbit charge models."""
from pathlib import Path
import numpy as np
root=Path('response2')
tags=['simple','rounded','smooth','one','static','linear','match','energy','free']
def export():
    src=Path('signed/states/state.py').read_text()
    dst=root/'states'
    dst.mkdir(exist_ok=True)
    src=src.replace('def power_push(x,p):','def power_step(x,p):')
    src=src.replace("*p[j.asarray(POWER_IDX)]","*j.asarray(p)[j.asarray(POWER_IDX)]").replace(",a[j.asarray(POWER_IDX)]",",j.asarray(a)[j.asarray(POWER_IDX)]")
    i=src.index('@jax.custom_jvp\ndef power_pull')
    j=src.index('@power_pull.defjvp')
    src=src[:i]+'''def power_push(x,p):
    return jax.lax.fori_loop(0,3,lambda i,z:power_step(z,p/3.),x)

@jax.custom_jvp
def power_pull(y,p):
    def backward(i,current):
        def active(t):
            return (t[0]<96)&(t[2]>2.e-15)
        def step(t):
            k,x,_=t
            z=current-(power_step(x,p/3.)-x)
            return k+1,z,j.max(j.abs(z-x))
        return jax.lax.while_loop(active,step,(0,current,j.array(1.,dtype=y.dtype)))[1]
    return jax.lax.fori_loop(0,3,backward,y)

'''+src[j:]
    (dst/'state.py').write_text(src)
    m=dict(np.load(root/'experiment.npz'))|dict(np.load(root/'radial.npz'))
    for b in (310052,685120):
        w=dict(np.load(f'geometry/steps18/scaled_{b}.npz'))
        for tag in tags:
            a,p=np.split(m[tag],2)
            assert abs(p).sum()/3<.65 and not a[17:].any() and not p[17:].any()
            np.savez(dst/f'{tag}_{b}.npz',**w,power_delta=a[:17],power_flow=p[:17])
if __name__=='__main__':export()
