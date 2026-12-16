# SPDX-License-Identifier: Apache-2.0
"""Mixed kinetic estimator on arbitrary closed-shell polarized cells."""
from star_energy import *
from star_law import theory
from cell_bank import par,ct,vector,widths
from base import tau50,mul,dot,weights
from density_path import mat,labels
from response import spectral
from arc_score import cost,describe,diag,valid,rhat
from cell_score import compare
from collective import fields_q
cache=Path('.star')
js=[4,8,16,24,32]
@lru_cache(None)
def tensor(n,tri):
    A=geometry(tri)[0]
    fn=ct.CDLL('./star_radial.so').fields
    fn.argtypes=[ct.c_int,ct.c_int,ct.c_double]+[ct.c_void_p]*9
    fn.restype=None
    def fields(x,v):
        t=len(x)
        m=2*n
        x,v=map(np.ascontiguousarray,(x,v))
        assert x.shape==(t,n,2) and v.shape==(t,m) and x.dtype==v.dtype==np.float64 and n>=7
        arrays=[np.zeros((t,*s)) for s in [(6,),(m,6),(m,),(m,m),(m,m)]]
        fn(t,n,n/26,*(a.ctypes.data for a in (A,par,x,v,*arrays)))
        return arrays[2:]
    return fields
def shells(n,tri):
    K,G,q,O=modes(n,tri,np.sqrt(4*np.pi*14.5/26))
    u,idx,inv=np.unique(q.round(10),return_index=True,return_inverse=True)
    return G,q[idx],O[idx],np.eye(len(u))[inv]
@lru_cache(None)
def jets(n,tri,r):
    A,R,images,cut,u,eta,p,K,G=config(n,tri,r)
    ii,jj=np.triu_indices(n,1)
    star,beta=geometry(tri)[2:4]
    M=shells(n,tri)[3]
    c=r/3*np.sqrt(26*np.pi)/2*poly.coef
    def local(y):
        x=y.reshape(n,2)
        d=x[ii]-x[jj]
        ph=2*j.pi*d@star.T
        chord=beta*n/(2*j.pi)*(1-j.cos(ph)).sum(1)
        pair=j.exp(-chord[:,None]/j.array(widths)**2).sum(0)
        z=(d-j.round(d@R)@A)[:,None,:]+images
        t=j.minimum(j.linalg.norm(z,axis=2)/cut,1.)
        def radial(co):
            v=0.
            for a in co[::-1]:v=v*t+a
            return (v*(t-1)**3).sum()
        a=x@G.T
        modes=j.sin(a).sum(0)**2+j.cos(a).sum(0)**2-n
        return j.concatenate([pair,j.array([radial(u)+modes@p,radial(c)]),modes@M/n])
    def jet(x):
        f,b=jax.vjp(local,x.ravel())
        return f,jax.vmap(b)(j.eye(len(f)))[0].T
    return jax.jit(jax.vmap(jet))
def features(x,n,tri,r):
    t=tau50*(r/50)**1.5
    L=r*np.sqrt(n*np.pi)
    k=-L*L/(2*t)
    V,B=ewald(x,tri,soft=L/(4*np.sqrt(t)))
    fn=tensor(n,tri)
    g,H,_=fn(x,np.zeros((len(x),2*n)))
    b=np.linalg.solve(np.eye(2*n)+16*(H@H),g[...,None])[...,0]
    h=mul(H,b)
    db=fn(x,b)[2]
    dh=fn(x,h)[2]
    f=np.column_stack([-t*V/L,k*dot(g,g),k*dot(g,b),k*dot(g,h)])
    d=np.stack([-t*B/L,2*k*mul(H,g),2*k*(h-16*mul(db,h)),k*(2*mul(H,h)+mul(db,b)-16*mul(dh,h))],axis=2)
    a,c=map(np.asarray,jets(n,tri,r)(x))
    return np.column_stack([f,a]),np.concatenate([d,c],axis=2)
def group(n,tri,r,x,u,e,steps,extra=None):
    L=r*np.sqrt(n*np.pi)
    s=1.e6/(2*n*L**2)
    f,g=features(x,n,tri,r)
    if extra is not None:
        a,b=extra(f,g)
        f=np.column_stack([f,a])
        g=np.concatenate([g,b],axis=2)
    R=np.concatenate([u[:,:,None],g],2)
    y=x.copy()
    v=u.copy()
    ld=np.zeros(len(x))
    div=ld.copy()
    V=ewald(x,tri)
    out=[]
    for m in range(1,max(steps)+1):
        d,H,T=tensor(n,tri)(y,v)
        J=np.eye(2*n)+H/8
        sg,ell=np.linalg.slogdet(J)
        assert (sg>0).all()
        ld+=ell
        inv=np.linalg.inv(J)
        div-=np.einsum('nij,nij->n',inv,T)/8
        R=inv@R
        v=mul(J,v)
        y+=d.reshape(y.shape)/8
        if m in steps:
            pot=1e6*ewald(y,tri)/(n*L)
            energy=e+pot-1e6*V/(n*L)+s*(div-dot(u,u)+dot(R[:,:,0],R[:,:,0]))
            B=R[:,:,1:]
            l=2*s*(np.einsum('ni,nij->nj',R[:,:,0],B)-np.einsum('ni,nij->nj',u,g))
            out.append((np.column_stack([ld,energy]),l,s*(B.transpose(0,2,1)@B),pot))
    return f,out
def generate(name,steps=js):
    cache.mkdir(exist_ok=True)
    n,tri,r,z=fetch(name)
    a=np.load(root/(name+'_energy.npz'))
    x=z['data'][:,:,:2*n].copy().reshape(-1,n,2)
    u,e=a['g'],a['e']
    chunks=[group(n,tri,r,x[i:i+32],u[i:i+32],e[i:i+32],steps) for i in range(0,len(x),32)]
    f=np.vstack([c[0] for c in chunks])
    for i,m in enumerate(steps):
        z,l,h,pot=[np.concatenate(v) for v in zip(*[c[1][i] for c in chunks])]
        np.savez(cache/f'{name}_{m}.npz',z=z.reshape(24,80,2),a=f,l=l,h=h,pot=pot)
    print(name,'bank',flush=True)
def bank(name,m):return list(np.load(cache/f'{name}_{m}.npz').values())
def vectors(n,tri,r,steps=js):
    d=12+len(shells(n,tri)[1])
    out={}
    for m in steps:
        if m<=8:
            for i in [4,8]:out[f's{m}_{i}']=(m,np.pad(spectral*i/8,(0,d-4)))
        else:
            for key in ['old','fit','spectral','pair']:
                out[f'{m}_{key}']=(m,vector(r,m,key)[:d])
    return out
def arms(name,steps=js):
    n,tri,r,raw=fetch(name)
    choices=vectors(n,tri,r,steps)
    out={}
    for m in steps:
        z,f,l,h,V=bank(name,m)
        for key,(i,v) in choices.items():
            if i==m:out[key]=cost(z,f,l,h,v)
    np.savez_compressed(root/(name+'_arms.npz'),**out)
if __name__=='__main__':
    for name in read(sys.argv[1]):
        generate(name)
        arms(name)
