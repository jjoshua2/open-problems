# SPDX-License-Identifier: Apache-2.0
"""Run verifier local-energy code on stored configurations, separate from scoring."""
from cases import key_for
from common import *
import os,sys
import jax
import jax.numpy as j
jax.config.update('jax_enable_x64',True)
from qrec_verify import continuum as C
from qrec_verify.instance import target
import state_ext_lean as S
import state_transfer as T

def check(s):
    z=np.load(f'metrics/{s}.npz')
    n,rs,L=dims(s)
    a=json.loads((Path('instances')/(key_for(s)+'.json')).read_text())
    assert a['instance_id']=='HEG2D/square_'+key_for(s)
    d=dict(np.load(f'models/{s}/params.npz'))
    cell=C.cell_from_instance(a)
    base=S.build(a)
    class State:
        @staticmethod
        def apply(params,x):return base(params,x)
    local=C.local_energy_parts_fn(State,d,cell,C.Ewald.build(cell.A),'hessian')
    X=z['x']*L
    measured=np.array([jax.device_get(v) for v in jax.jit(local)(j.asarray(X))])
    expected=z['base'][:8,0]
    diff=np.max(abs(measured[0].real*1.e6/n-expected))
    print(s,'local energy',diff,flush=True)
    assert diff<.001
    model=T.build(a)
    x=z['x'].reshape(-1,n,2).copy()
    y=x.copy()
    steps=8 if n<=74 else 12
    for i in range(steps):
        f,b,g,H,D=fields(y,np.zeros_like(z['x']),n/26)
        if i==0:
            F,B=features(f,b,g,H,n/26,np.sqrt(rs/50))
        y+=g.reshape(y.shape)/steps
    sign,log=jax.jit(base)(d,X)
    perm=y.copy()
    perm[:,[0,1]]=perm[:,[1,0]]
    wrap=y.copy()
    wrap[:,3,0]+=1.
    ss,ll=jax.jit(model)(d,np.vstack([y,perm,wrap]).reshape(-1,2*n)*L)
    np.testing.assert_array_equal(ss,np.r_[sign,-sign,sign])
    err=float(abs(ll.reshape(3,-1)-log-F@seedpar).max())
    assert err<1.e-7
    out=dict(instance=s,n_check=len(X),target=float(target(a)['energy']/n),local_error=float(diff),layer_log_error=err)
    Path(f'metrics/check_{s}.json').write_text(json.dumps(out,indent=2))
    print(s,'layer',err,flush=True)
    jax.clear_caches()
if __name__=='__main__':
    pending=sys.argv[1:]
    while pending:
        ready=[s for s in pending if Path(f'metrics/{s}.npz').exists()]
        if not ready:
            time.sleep(1)
            continue
        s=ready[0]
        pending.remove(s)
        time.sleep(.2)
        check(s)
