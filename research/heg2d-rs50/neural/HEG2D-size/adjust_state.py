# SPDX-License-Identifier: Apache-2.0
"""Evaluate the frozen finite updates directly on physical coordinates."""
from adjust_plan import *
import cell_state
def config(tri,r,key):
    if key in ('shape_solo','eb_solo','solo_flow','solo_both'):
        from adjust_ablate import vectors
        b,mu=vectors()
        return adapt(b[key],tri,r),mu@b[key]*np.sqrt(r/50)
    a=read('plan')['arms'][key]
    return adapt(a['b'],tri,r),a['offset']*np.sqrt(r/50)
def model(tri,r,key='shape_dual'):
    """Return a JAX (batch,52) -> sign, logabs function. Input units are bohr."""
    b,mu=config(tri,r,key)
    pull,push=funcs(tri,r,True)
    A,R,star,beta,K,G,cg,mg,u,c,w,bb,*_=cell26.params(tri,r,False)
    i,h=np.triu_indices(26,1)
    channel=((i<13)!=(h<13)).astype(int)
    def correction(x,y,shape):
        z=x.reshape(26,2)
        ph=2*j.pi*(z[i]-z[h])@star.T
        dist=beta*26/(2*j.pi**2)*(1-j.cos(ph)).sum(1)
        q=.5*j.exp(-.5*((dist[:,None]-cell26.nn.CENTERS)/cell26.nn.WIDTHS)**2)
        Q=j.zeros((26,2,6)).at[i,channel].add(q).at[h,channel].add(q)
        U=j.tanh(Q.reshape(26,12)@w+bb).sum(0)
        v=U@b[:64]+shape@b[64:74]+pull(x)@b[74:]+push(y)@b[92:97]-mu
        return cap(v)[0]
    return cell_state.build(tri,r,m=16,key='old',correction=correction)
def verify(name,key):
    tri,r,a,*_=spec(name)
    x,u=cb.positions(a[:3,0],26)
    b,mu=config(tri,r,key)
    y,J,_=flow(x,tri)
    F,G,_,_=jet(x,tri,r)
    v=rd.arm(16,r)
    h,g=cap(F@b-mu)
    grad=u+G[:,:,64:74]@v+g[:,None]*(G@b)
    expect=np.linalg.solve(J.transpose(0,2,1),grad[:,:,None])[:,:,0]
    s,l=map(np.array,zip(*[cell26.wave(q,cell26.params(tri,r,False)) for q in x]))
    app=model(tri,r,key)
    def fn(q):
        sign,val=app(q[None]*r*np.sqrt(26*np.pi))
        return val[0],sign[0]
    (val,sg),der=jax.jit(jax.vmap(jax.value_and_grad(fn,has_aux=True)))(y.reshape(-1,52))
    np.testing.assert_array_equal(sg,s)
    err=np.array([abs(np.asarray(val)-l-F[:,64:74]@v-h).max(),abs(np.asarray(der)-expect).max()])
    print(name,key,err,flush=True)
    assert max(err)<1.e-7
    jax.clear_caches()
    return err
if __name__=='__main__':
    save(root/'inverse.json',{k:verify(k,a) for k,a in [('fresh','eb_dual'),('tri42','shape_dual')]})
