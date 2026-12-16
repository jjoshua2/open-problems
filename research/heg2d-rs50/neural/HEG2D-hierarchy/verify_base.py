# SPDX-License-Identifier: Apache-2.0
"""Use the original JAX code to check highly compressed and ordinary amplitudes."""
from audit import *
import json,state_capped
import jax
jax.config.update('jax_enable_x64',True)
import state_ext_lean,state_ext_nj
def verify(label):
    s=key_for(label)
    a,x=data(label)
    inst=json.loads((E/'instances'/(s+'.json') if label in SELECTED else T/'instances'/('HEG2D_square_'+s+'.json')).read_text())
    n,rs,L=dims(s)
    t=np.array([1.,.85,.7,.55,.4,.3,.25,.22,.19,.16,.14,.12,.10,.08,.06,.04])
    y=(.5+(x[None]-.5)*t[:,None,None,None]).reshape(-1,n,2)
    build=state_ext_nj.build if 'nn_w' in a else state_ext_lean.build
    model=jax.jit(build(inst))
    v=np.asarray(model(dict(a),y.reshape(len(y),-1)*L)[1]).reshape(len(t),-1)
    v=v-v[:1]
    q=sjb(y,s,a).reshape(len(t),-1)
    err=float(abs(q-q[:1]-v).max())
    assert np.isfinite(v).all() and err<.05,(label,err)
    build=state_capped.build_neural if 'nn_w' in a else state_capped.build
    cap_sign,cap_log=jax.jit(build(inst))(dict(a),y.reshape(len(y),-1)*L)
    np.testing.assert_array_equal(cap_sign,model(dict(a),y.reshape(len(y),-1)*L)[0])
    u,w=sjb(y,s,a,True)
    ref=(u+(cap(w)-w).sum(axis=1)).reshape(len(t),-1)
    cv=np.asarray(cap_log).reshape(len(t),-1)
    cerr=float(abs(ref-ref[:1]-cv+cv[:1]).max())
    assert np.isfinite(cv).all() and cerr<.05,(label,cerr)
    print(label,err,cerr,round(float(v[1:].max()),2),round(float((cv-cv[:1])[1:].max()),2),flush=True)
    jax.clear_caches()
    return dict(error=err,peak=float(v[1:].max()),cap_error=cerr,cap_peak=float((cv-cv[:1])[1:].max()))
if __name__=='__main__':
    results={s:verify(s) for s in old+list(SELECTED)}
    save('verified_base.json',results)
