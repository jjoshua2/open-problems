# SPDX-License-Identifier: Apache-2.0
import jax
jax.config.update("jax_enable_x64",True)
import jax.numpy as j
from evaluate_triads import *
from modes import L
from states.state import build,build_reference,log_extra
instance=dict(model="HEG2D",lattice="square",params=dict(N_up=13,N_dn=13,rs=50.))
base=build_reference(instance)
trial=build(instance)
@jax.jit
def diff(p,y):
    fn=lambda x:log_extra(p,x.reshape(26,2))
    return jax.grad(fn)(y),j.trace(jax.hessian(fn)(y))
def check():
    rows=[]
    for b,s in [(310052,975431),(685120,975435)]:
        y=np.load('parity_inputs.npz')[str(s)]
        x=y+motion(y,P[8:])
        perm=x.copy()
        perm[:,[0,2]]=perm[:,[2,0]]
        wrap=x.copy()
        wrap[:,15,0]+=1
        q=dict(np.load(ROOT/f'joint_{b}.npz'))
        sig,lv=base(q,j.asarray(y.reshape(-1,52)*L))
        for tag,d in dict(np.load('models.npz')).items():
            p=dict(np.load(f'states/{tag}_{b}.npz'))
            sign,log=trial(p,j.asarray(np.vstack([x,perm,wrap]).reshape(-1,52)*L))
            f,grad,lap=transform(y,select(range(len(keys))),d[:,None])
            np.testing.assert_array_equal(sign,np.r_[sig,-sig,sig])
            err=float(np.max(abs(np.asarray(log).reshape(3,-1)-lv[None]-f[:,0])))
            assert err<1e-8,err
            dg,dl=diff(p,j.asarray(y[0].ravel()))
            gerr=float(abs(dg-grad[0,:,0]).max())
            lerr=float(abs(dl-lap[0,0]))
            assert gerr<1e-10 and lerr<1e-8
            rows.append(dict(base=b,tag=tag,logerr=err,graderr=gerr,laperr=lerr))
            print(rows[-1],flush=True)
    Path("parity.json").write_text(json.dumps(rows,indent=2))
if __name__=='__main__':check()
