# SPDX-License-Identifier: Apache-2.0
"""Double precision check of the volume gradient against JAX autodiff and a directional difference."""
from geometry_fields import *
import jax
jax.config.update('jax_enable_x64',True)
import jax.numpy as j
from flow.states.state import push
@jax.jit
def verify(r,t):
    def log(z):
        return j.linalg.slogdet(jax.jacfwd(push)(z,t))[1]
    return jax.value_and_grad(log)(r)
def run():
    rows=[]
    for s in fresh+archive:
        a=np.load(src(s))
        x,v=a['x'][::1600],a['v'][::1600]
        y,L,dL,Q,div,dd=path(x,v,True)
        eps=1.e-5/np.max(abs(v),axis=1)
        diffs=[path(x+sign*eps[:,None,None]*v.reshape(x.shape),v)[1] for sign in [1,-1]]
        fd=abs((diffs[0]-diffs[1])/(2*eps)-(dL*v).sum(1)).max()
        err=[]
        for pos,l,g in zip(x,L,dL):
            jval,jgrad=verify(pos.ravel(),p)
            err.append([float(abs(jval-l)),float(abs(jgrad-g).max())])
        assert np.max(err)<1e-9 and fd<1.e-5
        row=dict(seed=s,n=len(x),logdet=max(v[0] for v in err),gradient=max(v[1] for v in err),directional=fd)
        print(row,flush=True)
        rows.append(row)
    (results/'jacobian_checks.json').write_text(json.dumps(rows,indent=2))
if __name__=='__main__':run()
