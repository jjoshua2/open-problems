# SPDX-License-Identifier: Apache-2.0
"""Directional contact bias from determinant cofactors and inverse strain."""
import state25 as st
from base import *
from base import _closed_shell
import jax

def prepare():
    # Same compact patch as smooth_eta, with transferred radial cutoff.
    s=Path('_state.py').read_text()
    line='e = horner_cut(dist, Ce)[:, None] * dp'
    assert s.count(line)==1
    s=s.replace(line,'''slope = 3*Lc**2*Ce[:,0]-Lc**3*Ce[:,1]
        patch = slope*dist*jnp.maximum(1-dist/(.08*instance["params"]["rs"]),0.)**3
        e = (horner_cut(dist,Ce)-jnp.where(samej,patch,0.))[:,None]*dp''')
    Path('cache').mkdir(exist_ok=True)
    Path('cache/__init__.py').touch()
    Path('cache/_contact25.py').write_text(s)

def propagate(x):
    n=len(x)
    y=x[None].copy()
    G=np.eye(2)
    for _ in range(8):
        d,h=fields(y,np.zeros((1,2*n)),n/26)[2:4]
        G=(np.eye(2)+(h[0,:2,:2]-h[0,:2,2:4])/8)@G
        y+=d.reshape(y.shape)/8
    return y[0],G

def bias(x,L,p,dirs):
    n=len(x)
    y,G=propagate(x)
    a=np.linalg.solve(G,dirs.T).T
    d=x[:,None]-x[None]
    d=(d-np.rint(d))*L
    r=np.linalg.norm(d,axis=-1)
    H=p['cutoff']
    poly=np.polynomial.Polynomial(p['eta_par'])*np.polynomial.Polynomial([-H,1.])**3
    eta=poly(np.minimum(H,r))
    z=L*x+(eta[:,:,None]*d).sum(1)
    b=r[0,2:]
    assert b.min()>.08*25
    C=(1+2*poly(0)+eta[0,2:].sum())*np.eye(2)
    C+=d[0,2:].T@((poly.deriv()(np.minimum(H,b))/b)[:,None]*d[0,2:])
    K=_closed_shell(n,L)
    v=z[1:]@K.T
    mat=np.column_stack([np.ones(n-1),np.cos(v),np.sin(v)])
    w=np.linalg.svd(mat)[2][-1]
    grad=np.vstack([np.zeros(2),-np.sin(v[0])[:,None]*K,np.cos(v[0])[:,None]*K])
    g=grad.T@w
    den=a@C.T@g
    angle=abs(den)/(np.linalg.norm(a@C.T,axis=1)*np.linalg.norm(g))
    return y,2*poly.deriv()(0)*np.linalg.norm(a,axis=1)*(a@g)/den,angle

def check(n):
    inst,p=st.generate(n)
    k=st.ft.tests['test'+str(n)]
    L=box(k)[3]
    x=positions(np.load(Path(st.ft.folder,k+'.npz'))['rows'][:6,0],n)[0]
    x[:,1]=x[:,0]
    phi=np.pi*(.031+np.arange(4)/4)
    dirs=np.column_stack([np.cos(phi),np.sin(phi)])
    y,pred,angle=map(np.array,zip(*(bias(t,L,p,dirs) for t in x)))
    radii=.0005*2.**np.arange(4)
    t=np.broadcast_to(L*y,(4,2,4,*x.shape)).copy()
    d=radii[:,None,None,None,None]*np.array([-1.,1.])[None,:,None,None,None]*dirs[None,None,:,None,:]/2
    t[:,:,:,:,0]+=d
    t[:,:,:,:,1]-=d
    pts=t.reshape(-1,2*n)
    out=dict(prediction=pred,alignment=angle)
    for repair in [False,True]:
        fn=jax.jit(st.build(inst,repair=repair))
        logs=np.concatenate([np.asarray(fn(p,pts[i:i+48])[1]) for i in range(0,len(pts),48)])
        assert np.isfinite(logs).all()
        f=logs.reshape(4,2,4,len(x)).mean(1)-np.log(radii[:,None,None])
        m=np.diff(f,axis=0)/np.diff(radii)[:,None,None]
        b=(2*m[:-1]-m[1:]).transpose(0,2,1)-1/3
        err=abs(b[0]-(0 if repair else pred))
        out['patched' if repair else 'original']=dict(bias=b[0],coarse=b[1],median=np.median(abs(b[0])),
                                                    worst=abs(b[0]).max(),error=err.max(),refinement=abs(b[0]-b[1]).max())
        print(n,repair,angle.min(),np.median(abs(b[0])),abs(b[0]).max(),err.max(),abs(b[0]-b[1]).max(),flush=True)
        jax.clear_caches()
    return out
if __name__=='__main__':
    prepare()
    from cache import _contact25
    import mode_checks as mc
    def patched(inst):
        return lambda p,x:_contact25.build(dict(inst,cutoff=p['cutoff']))(p,x)
    old=mc.ca.build_base
    try:
        mc.ca.build_base=patched
        save('patch25_checks.json',{name:mc.screen(name) for name in st.ft.tests})
    finally:mc.ca.build_base=old
    save('contact25.json',{str(n):check(n) for n in (29,37)})
