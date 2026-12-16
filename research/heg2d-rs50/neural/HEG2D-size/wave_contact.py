# SPDX-License-Identifier: Apache-2.0
"""Angular cusp decomposition with and without the transported radial term and node patch."""
import jax
import numpy as np
from pathlib import Path
from base import box,fields,positions,save,reciprocal
import wave_state as state, wave_forecast as wf, contact25
from verify_state import wrap

def check(name):
    from cache import _contact25
    k=wf.keys[name]
    n,r,up,L=box(k)
    inst,p=state.generate(name)
    x=positions(np.load(Path(wf.folder,k+'.npz'))['rows'][:6,0],n)[0]
    phi=np.pi*(.031+np.arange(4)/4)
    dirs=np.stack([np.cos(phi),np.sin(phi)],1)
    radii=.0005*2.**np.arange(4)
    shift=jax.vmap(state.builder(k,up<n))
    def builder(repair):
        def base(inst):
            old=state.build_base(inst)
            def apply(q,z):
                if repair:s,w=_contact25.build(dict(inst,cutoff=q['cutoff']))(q,z)
                else:s,w=old(q,z)
                return s,w+shift(z/L)
            return apply
        return base
    def logs(q,z):
        return (wrap(inst,builder(False)(inst),reciprocal(r))(q,z)[1],
                state.build(inst)(q,z)[1],state.quarter(inst,builder(True))(q,z)[1])
    fn=jax.jit(logs)
    out={}
    for i in ([1,up] if up<n else [1]):
        # Coincidence is invariant under the spin-independent map.
        y=x.copy()
        y[:,i]=y[:,0]
        G=np.broadcast_to(np.eye(2),(len(x),2,2)).copy()
        for j in range(8):
            d,h=fields(y,np.zeros((len(x),2*n)),n/26)[2:4]
            G=(np.eye(2)+(h[:,:2,:2]-h[:,:2,2*i:2*i+2])/8)@G
            y+=d.reshape(y.shape)/8
        gamma=1/3 if i==1 else 1.
        pred=gamma*(np.linalg.norm(np.linalg.inv(G)@dirs.T,axis=1)-1.)
        t=np.broadcast_to(L*y,(4,2,4,*x.shape)).copy()
        a=radii[:,None,None,None,None]*np.array([-1.,1.])[None,:,None,None,None]*dirs[None,None,:,None,:]/2
        t[:,:,:,:,0]+=a
        t[:,:,:,:,i]-=a
        pts=t.reshape(-1,2*n)
        z=np.concatenate([np.asarray(fn(p,pts[lo:lo+24])) for lo in range(0,len(pts),24)],axis=1)
        assert np.isfinite(z).all()
        f=z.reshape(3,4,2,4,len(x)).mean(2)
        if i==1:f-=np.log(radii[None,:,None,None])
        m=np.diff(f,axis=1)/np.diff(radii)[None,:,None,None]
        b=(2*m[:,:-1]-m[:,1:]).transpose(0,1,3,2)-gamma
        err=np.max(abs(b[0,0]-b[1,0]-pred))
        tag='same' if i==1 else 'opposite'
        out[tag]=dict(predicted_radial_bias=pred,observed=b[:,0],coarse=b[:,1],error=err,
                      median=np.median(abs(b[:,0]),axis=(1,2)),worst=np.max(abs(b[:,0]),axis=(1,2)))
        print(name,tag,err,out[tag]['median'],out[tag]['worst'],flush=True)
    jax.clear_caches()
    return out
if __name__=='__main__':
    contact25.prepare()
    save('wave_contact.json',{name:check(name) for name in wf.keys})
