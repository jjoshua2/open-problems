# SPDX-License-Identifier: Apache-2.0
"""Check rare-event ratios, derivatives and radial quadrature on held slices."""
import jax
jax.config.update('jax_enable_x64',True)
import smooth_eta
from contact_energy import *
from true_cusp import build as corrected

def verify(k):
    n,r,up,L=box(k)
    inst=old/'instances'/(k+'.json')
    os.environ['HEG_INSTANCE']=str(inst)
    import _sampler as core
    p=params(k)
    par=core.from_patunz(p)
    rows=raw_data(k)['rows']
    x=positions(rows.reshape(-1,4*n+2),n)[0]
    row,rays=geometry(x,up,.8*r/L)
    pts=rays(np.array([.03*r/L]))[:4].copy()
    app=smooth_eta.build(json.loads(inst.read_text()))
    full=corrected(json.loads(inst.read_text()))
    def log(v):return app(p,v[None]*L)[1][0]
    a=np.array([core.logpsi(z,*par,1.,.08)[1] for z in pts])
    g=np.array([core.kinetic_with_grad(z,*par,1.,.08)[1] for z in pts])
    b,h=jax.jit(jax.vmap(jax.value_and_grad(log)))(pts.reshape(len(pts),-1))
    np.testing.assert_allclose(a,b,atol=1e-8,rtol=0.)
    np.testing.assert_allclose(g,h,atol=1e-6,rtol=0.)
    ld,u,V=forward(pts,np.repeat(g[:,:,None],2,axis=2),n,r,L,up)
    y=pts.copy()
    l=np.zeros(len(pts))
    for _ in range(8):
        D,H=fields(y,g,n/26)[2:4]
        l+=np.linalg.slogdet(np.eye(2*n)+H/8)[1]
        y+=D.reshape(y.shape)/8
    def log1(v):return full(p,v[None]*L)[1][0]
    val,grad=jax.jit(jax.vmap(jax.value_and_grad(log1)))(y.reshape(len(y),-1))
    em=float(abs(2*(val-a)+l-ld).max())
    eg=float(abs(grad-u[:,:,0]).max())
    assert em<1e-7 and eg<1e-5
    # Refine both radial quadratures on one identical slice per chain.
    raw=rows[:,:4]
    original=np.load('rare/'+k+'_draws.npz')['original']
    original[:,:,1,0]+=fw.batch(k,rows[0,:1])[0,7,0]-original[0,0,1,0]
    prior=np.load('rare/'+k+'_draws.npz')['z'][:,:4]
    refined=conditional(k,raw,core,par,original[:,:,1],.8,10,24)
    norm=(abs(refined-prior).sum((0,1))/np.maximum(1e-25,abs(refined).sum((0,1))))
    out=dict(log_error=em,gradient_error=eg,relative_l1_change=norm)
    print(out,flush=True)
    save('rare/'+k+'_verify.json',out)
if __name__=='__main__':verify(sys.argv[1])
