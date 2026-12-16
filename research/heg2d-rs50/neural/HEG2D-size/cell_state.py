# SPDX-License-Identifier: Apache-2.0
"""Evaluate the transported wavefunction at Cartesian positions, without a draw bank."""
from cell_bank import *
from scipy.special import erfc
from jax.scipy.special import erf as jerf,erfc as jerfc

def build(tri,r,m=16,key='fit',radial=None,correction=None,native=None):
    """Return a callable on (batch,52) Cartesian positions in bohr, up spins first."""
    if key not in ('fit','old') or m not in range(16,33,2):raise ValueError('unsupported trial')
    L=np.sqrt(26*np.pi)*r
    tau=tau50*(r/50)**1.5
    coeff=vector(r,m,key)
    if radial is not None:coeff[4:10]+=np.asarray(radial)
    p,a,b,c=coeff[:4]
    A,R,star,beta=geometry(tri)[:4]
    base=state(tri,r,False) if native is None else native
    shifts=np.array([(a,b) for a in range(-2,3) for b in range(-2,3)])@A
    images=shifts[np.linalg.norm(shifts,axis=1)>0]
    G=np.array([(a,b) for a in range(10) for b in range(-9,10) if a or b>0])@R.T
    norm=np.linalg.norm(G,axis=1)
    weights=erfc(np.pi*norm/3.5)/norm
    alpha=4*np.pi**2*np.array([.65,1.,1.6,2.5,4.,6.5])
    def diff(x):
        z=x.reshape(26,2)
        d=z[ii]-z[jj]
        return d-j.round(d@R)@A
    def field(x):
        v=diff(x)[:,None,:]+shifts
        t=j.sum(v*v,axis=-1)
        w=-j.pi/156*(j.exp(-alpha*t[:,:,None])@par)
        u=j.sum(w[:,:,None]*v,axis=1)
        return j.zeros((26,2)).at[ii].add(u).at[jj].add(-u).ravel()
    def amplitude(x,y):
        z=x.reshape(26,2)
        d=diff(x)
        q=j.linalg.norm(d,axis=1)
        e=j.linalg.norm(d[:,None,:]+images,axis=2)
        short=((jerf(L/(4*j.sqrt(tau))*q)-jerf(3.5*q))/q).sum()+(jerfc(3.5*e)/e).sum()
        ph=2*j.pi*z@G.T
        V=(short+weights@(j.sin(ph).sum(0)**2+j.cos(ph).sum(0)**2-26))/L
        D=field(x)
        H=jax.jacfwd(field)(x)
        u=j.linalg.solve(j.eye(52)+16*H.T@H,D)
        score=a*(D@D)+D@(b*u+c*H@u)
        chord=beta*26/j.pi*(j.sin(j.pi*d@star.T)**2).sum(1)
        pairs=j.exp(-chord[:,None]/j.array(widths)**2).sum(0)
        if correction is not None:
            spec=-L**2/(2*tau)*j.array([D@D,D@u,D@(H@u)])
            f=j.concatenate([j.array([-tau*V]),spec,pairs])
            return f@coeff[:10]+correction(x,y,f)
        pair=pairs@coeff[4:10]
        return -p*tau*V-L**2/(2*tau)*score+pair
    def forward(x):
        return jax.lax.fori_loop(0,m,lambda i,z:z+field(z)/8,x)
    @jax.custom_jvp
    def inverse(y):
        def invert(i,target):
            def step(t):
                k,x,_=t
                xn=target-field(x)/8
                return k+1,xn,j.max(j.abs(xn-x))
            _,v,err=jax.lax.while_loop(lambda s:(s[0]<160)&(s[2]>2.e-15),step,(0,target,j.array(1.)))
            return j.where(err<1.e-12,v,j.nan)
        return jax.lax.fori_loop(0,m,invert,y)
    @inverse.defjvp
    def inv_jvp(primals,tangents):
        x=inverse(primals[0])
        return x,j.linalg.solve(jax.jacfwd(forward)(x),tangents[0])
    def one(y):
        x=inverse(y/L)
        sign,l=base(x)
        return sign,l+amplitude(x,y/L)
    return jax.vmap(one)

def verify(name,m):
    tri,r,a,*_=source(name)
    x,u=positions(a[:3,0],26)
    b=vector(r,m,'fit')
    F,B=features(x,tri,r)
    sign,l=map(np.array,zip(*[wave(q,params(tri,r,False)) for q in x]))
    L=np.sqrt(26*np.pi)*r
    grad=u+B@b
    for _ in range(m):
        D,H,_=tensor(tri)(x,grad)
        grad=np.linalg.solve(np.eye(52)+H/8,grad[...,None])[...,0]
        x+=D.reshape(x.shape)/8
    app=build(tri,r,m)
    def fn(v):
        sg,y=app(v[None]*L)
        return y[0],sg[0]
    (y,sg),g=jax.jit(jax.vmap(jax.value_and_grad(fn,has_aux=True)))(x.reshape(3,52))
    np.testing.assert_array_equal(sg,sign)
    err=np.array([abs(np.asarray(y)-l-F@b).max(),abs(np.asarray(g)-grad).max()])
    print(name,err,flush=True)
    assert err.max()<1.e-7
    jax.clear_caches()
    return err
if __name__=='__main__':save(root/'inverse.json',{n:verify(n,24) for n in ['tri42','metric']})
