# SPDX-License-Identifier: Apache-2.0
"""Direct trials, physical positions in bohr. Validate against independent estimators."""
import jax,jax.numpy as j
import cell26,cell_eval,cell_state
from first_train import vector,assign,nb,wave
from length_bridge import at,folder,batch,logs,potentials,np,L
from length_trial import trial,ap,save
def native(label,r):
    p=list(cell26.params(False,r,False))
    u,c,q,w,bb,a,bc,k=at(label,r)
    p[6]=q[np.searchsorted(nb.SHELLS,cell26.geometry(False)[-1])]
    p[8:15]=[u,c,w,bb,a,bc,k]
    fn=cell_eval.state(False,r,parameters=tuple(p))
    return jax.vmap(lambda x:fn(x/(r*np.sqrt(26*np.pi))))
def mapped(r,factor=1.):
    b,mu=trial(r)
    pull,push=ap.funcs(False,r,True)
    _,_,star,beta,_,_,_,_,_,_,w,bb,*_=cell26.params(False,r,False)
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
        return ap.cap(v[0])[0]+ap.cap(factor*v[1])[0]
    return cell_state.build(False,r,m=16,key='old',correction=correction)
def verify(name,r,label):
    x=np.load(folder/(name+'.npz'))['x'][::640].copy()
    s=r/50
    p=at(label,r)
    e,o,g=batch(x,p)
    d=np.random.default_rng(1357).normal(size=958)*.01
    def change(eps):return logs(x,assign(at(label,r),vector(p)+eps*d))
    err={'parameter_direction':abs((change(1.e-5)-change(-1.e-5))/2.e-5-o@d).max()}
    fn=native(label,r)
    def E(t):
        v=lambda z:fn(z[None]*L*s)[1][0]
        a=jax.grad(v)(t)
        return -.5*(a@a+j.trace(jax.hessian(v)(t)))/(26*(L*s)**2)
    ke=np.array(jax.jit(jax.vmap(E))(x.reshape(-1,52)))
    err['kinetic_Ha']=abs(ke-(e-potentials(x))/s**2).max()
    par=at('ref',r)
    u=batch(x,par)[2]
    y,J,_=ap.flow(x,False)
    f,G,_,_=ap.jet(x,False,r)
    b,c=trial(r)
    v=ap.rd.arm(16,r)
    val,g=ap.cap(f@b-c)
    target=logs(x,par)+f[:,64:74]@v+val.sum(1)
    dx=u+G[:,:,64:74]@v+np.einsum('nij,nj->ni',G@b,g)
    dy=np.linalg.solve(J.transpose(0,2,1),dx[:,:,None])[:,:,0]
    app=mapped(r)
    def one(z):
        sg,l=app(z[None]*(L*s))
        return l[0],sg[0]
    (val,sg),der=jax.jit(jax.vmap(jax.value_and_grad(one,has_aux=True)))(y.reshape(-1,52))
    np.testing.assert_array_equal(sg,[wave(z,par,1.,4.)[0] for z in x])
    err['log']=abs(np.asarray(val)-target).max()
    err['derivative']=abs(np.asarray(der)-dy).max()
    print(name,label,err,flush=True)
    assert max(err.values())<1.e-6 and err['kinetic_Ha']<1.e-10
    jax.clear_caches()
    return err
if __name__=='__main__':
    save(folder/'validation.json',{k:verify(n,r,k) for n,r,k in [('t1',50,'edge0_120'),('t3',42,'shift1_120')]})
