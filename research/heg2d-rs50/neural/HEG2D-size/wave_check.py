# SPDX-License-Identifier: Apache-2.0
"""Pressure checks of all shapes plus independent derivatives and antisymmetry."""
import sys
from base import *
import wave_score as ws, wave_bank as wb, mode_bank as mb, wave_forecast as wf
import check_action as ca, wave_state as state, size_checks, opposite_checks
from replay import read
import jax

def screen(name):
    k=mb.cases[name][1]
    b=mb.basepoint(name)
    best=read('wave_results/'+name)['best']
    v=ws.vecs(name,best)
    z=np.zeros(5)
    mat=dict(zero=z,width=np.eye(5)[0],boost=np.eye(5)[1]/3,check=v[ws.scalar(name)[0]]-b)
    mat.update(v)
    if name in wf.keys:
        mat['doubled_optimal']=np.array([1,best['doubled'][0],1,0,0])
        for f in [0,1]:
            for t in [-1,1]:mat[f'end_{f}_{t}']=np.array([1,t,f,0,0])
    m=np.stack(list(mat.values()))
    def shifts(x,k):
        f,g,_=mb.changes(x,k,mb.norm_change(name))
        return f@m.T,g@m.T
    act=ca.act
    old=act.dev,act.which,act.shifts,ca.load,ca.builder
    try:
        if name in mb.crossed.cases:ca.load=mb.crossed.load
        act.dev={}
        act.which=lambda k:list(mat)
        act.shifts=shifts
        ca.builder=lambda k:state.builder(k,name not in ws.converted)
        return ca.screen(name)
    finally:act.dev,act.which,act.shifts,ca.load,ca.builder=old

def verify(name):
    k=wf.keys[name]
    n,r,up,L=box(k)
    inst,p=state.generate(name)
    old=ca.load(name)
    assert inst==old[0]
    x,u=positions(old[2][:2,0],n)
    f,g,_=mb.changes(x,k,np.zeros(8))
    b=ws.vecs(name,read('wave_results/'+name)['best'])[ws.scalar(name)[0]]
    D,H=fields(x,np.zeros_like(u),n/26)[2:4]
    t=tau50*(r/50)**1.5
    c,d=reciprocal(r)[:2]
    v,w=potential(x,L,t)
    C,Q=gauss(x,L,up,r/4)
    z=u-c*t*w[:,:,2]-d*L**2/t*mul(H,D)-Q+g@b
    sign,val=size_checks.build_base(inst)(p,x.reshape(2,-1)*L)
    target=val-c*t*v[:,2]-d*L**2/(2*t)*dot(D,D)-C+f@b
    y=x.copy()
    for step in range(8):
        if step:D,H=fields(y,np.zeros_like(u),n/26)[2:4]
        z=np.linalg.solve(np.eye(2*n)+H/8,z[...,None])[...,0]
        y+=D.reshape(y.shape)/8
    Y,V=gauss(y,L,up,r/4)
    app=state.build(inst)
    def ev(y):
        s,w=app(p,y[None]*L)
        return w[0],s[0]
    flip=y.copy()
    flip[:,[0,1]]=flip[:,[1,0]]
    pts=np.concatenate([y,flip,(y+.23)%1])
    (logs,signs),grad=jax.jit(jax.vmap(jax.value_and_grad(ev,has_aux=True)))(pts.reshape(6,-1))
    np.testing.assert_array_equal(signs,np.r_[sign,-sign,sign])
    err=float(abs(logs.reshape(3,2)-target-Y).max())
    ge=float(abs(grad[:2]-z-V).max())
    assert max(err,ge)<1.e-6
    jax.clear_caches()
    return dict(log_error=err,gradient_error=ge)

def run(name):
    with wb.convention():
        out=dict(profile=screen(name))
        if name in wf.keys:
            k=wf.keys[name]
            out.update(base=size_checks.checks(k,wf.file(k),wf.folder,dict(primary=np.load(wf.file(k))['p'])),
                       doubled=opposite_checks.opposite(name),adapter=verify(name))
    save('wave_results/'+name+'_validation.json',out)

if __name__=='__main__':
    for name in sys.argv[1:] or ws.allnames:run(name)
