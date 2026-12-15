# SPDX-License-Identifier: Apache-2.0
"""Independent derivatives of the composed map and validation of packaged wavefunctions."""
from composite import *
from modes import L
import jax
jax.config.update('jax_enable_x64',True)
import jax.numpy as j
from flow.states.state import build,build_triads,flow_field
instance=dict(model='HEG2D',lattice='square',params=dict(N_up=13,N_dn=13,rs=50.))
old=jax.jit(build_triads(instance))
new=jax.jit(build(instance))
def forward(x,p):
    return jax.lax.fori_loop(0,12,lambda i,t:t+flow_field(t,p/12.),x)
@jax.jit
def checkjax(x,u,v,p):
    def ld(t):
        a=jax.jacfwd(forward)(t,p)
        return j.linalg.slogdet(a)[1],a
    (l,A),(dl,_)=jax.jvp(ld,(x,),(v,))
    return forward(x,p),j.linalg.solve(A.T,u),A@v,l,dl
def check():
    rows=[]
    for s,b in [(642891,310052),(642892,685120)]:
        z=np.load(folder/f'prep{s}.npz')
        x,u,v=[a[::800] for a in (z['x'],z['u'],z['v'])]
        for tag,p in dict(np.load(folder/'frozen.npz')).items():
            a,r,t,l,dl=maps(x,u,v,p)
            w=dict(np.load(folder/f'states/{tag}_{b}.npz'))
            os,ol=old(w,j.asarray(x.reshape(-1,52)*L))
            perm=a.copy()
            perm[:,[0,1]]=perm[:,[1,0]]
            wrap=a.copy()
            wrap[:,5,1]+=1
            rot=a[:,:,::-1].copy()
            translate=(a+[.33,-.27])%1.
            sign,lv=new(w,j.asarray(np.vstack([a,perm,wrap,rot,translate]).reshape(-1,52)*L))
            np.testing.assert_array_equal(sign,np.r_[os,-os,os,os,os])
            err=float(abs(lv.reshape(5,-1)-ol).max())
            assert err<1e-8
            diffs=[]
            for i in range(3):
                expected=(a[i].ravel(),r[i],t[i],l[i],dl[i])
                vals=checkjax(x[i].ravel(),u[i],v[i],p)
                diffs.append([float(abs(k-np.asarray(q)).max()) for k,q in zip(expected,vals)])
            assert np.max(diffs)<1e-8
            info=dict(seed=s,model=tag,logpsi=err,map_max=np.max(diffs,axis=0).tolist())
            print(info,flush=True)
            rows.append(info)
    (folder/'parity.json').write_text(json.dumps(rows,indent=2))
if __name__=='__main__':check()
