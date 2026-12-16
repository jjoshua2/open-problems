# SPDX-License-Identifier: Apache-2.0
"""Generalized cell version of arc_path. Real-space and reciprocal lengths share one metric."""
from cell_eval import *
from base import dot,mul,tau50,positions
from common import par
import ctypes as ct
from functools import lru_cache
from refine_model import widths
from arc_score import cost,describe,diag,valid,rhat
from response import spectral
from arc_affine import extrapolate,vec
from density_path import mat,labels
from pathlib import Path
cache=Path('.cell')
steps=[4,8]+list(range(16,33,2))

@lru_cache(None)
def tensor(tri):
    A=geometry(tri)[0]
    fn=ct.CDLL('./cell_radial.so').fields
    fn.argtypes=[ct.c_int,ct.c_int,ct.c_double]+[ct.c_void_p]*9
    fn.restype=None
    def fields(x,v):
        t=len(x)
        x,v=map(np.ascontiguousarray,(x,v))
        assert x.shape==(t,26,2) and v.shape==(t,52) and x.dtype==v.dtype==np.float64
        arrays=[np.zeros((t,*s)) for s in [(6,),(52,6),(52,),(52,52),(52,52)]]
        fn(t,26,1.,*(a.ctypes.data for a in (A,par,x,v,*arrays)))
        return arrays[2:]
    return fields
@lru_cache(None)
def local(tri):
    star,beta=geometry(tri)[2:4]
    sp=np.where((ii<13)==(jj<13),1.,-1.)
    def body(x):
        z=x.reshape(26,2)
        ph=2*j.pi*(z[ii]-z[jj])@star.T
        u=(1-j.cos(ph))/2
        q=u.sum(1)
        base=beta*26*q/j.pi
        flat=base+beta*26/(3*j.pi)*(u*u).sum(1)
        # Match the leading triangular distortion using a local square invariant.
        iso=flat-beta**2*26*j.sqrt(.75)/(3*j.pi)*q*q
        def radial(s):return j.exp(-s[:,None]/j.array(widths)**2)
        pair=radial(base)
        a=j.array([.8,1.3,2.])
        g=beta*j.sin(ph)@star*j.sqrt(26*j.pi)/(2*j.pi)
        w=j.exp(-base[:,None]/a**2)
        t=(g[:,0]+1j*g[:,1])[:,None]/a
        def angular(m):
            v=w*t**m
            y=j.zeros((26,3),dtype=j.complex128).at[ii].add(v).at[jj].add((-1)**m*v)
            b=y.real**2+y.imag**2
            return (4*b/(4+b)).sum(0)
        return j.concatenate([pair.sum(0),radial(flat).sum(0),radial(iso).sum(0),sp@pair,
                              *[angular(m) for m in [1,2,4,6]]])
    def jet(x):
        f,b=jax.vjp(body,x.ravel())
        return f,jax.vmap(b)(j.eye(len(f)))[0].T
    return jax.jit(jax.vmap(jet))
def features(x,tri,r):
    t=tau50*(r/50)**1.5
    L=r*np.sqrt(26*np.pi)
    k=-L*L/(2*t)
    V,B=ewald(x,tri,soft=L/(4*np.sqrt(t)))
    fn=tensor(tri)
    g,H,_=fn(x,np.zeros((len(x),52)))
    b=np.linalg.solve(np.eye(52)+16*(H@H),g[...,None])[...,0]
    h=mul(H,b)
    db=fn(x,b)[2]
    dh=fn(x,h)[2]
    f=np.column_stack([-t*V/L,k*dot(g,g),k*dot(g,b),k*dot(g,h)])
    d=np.stack([-t*B/L,2*k*mul(H,g),2*k*(h-16*mul(db,h)),k*(2*mul(H,h)+mul(db,b)-16*mul(dh,h))],axis=2)
    a,c=map(np.asarray,local(tri)(x))
    return np.column_stack([f,a]),np.concatenate([d,c],axis=2)
def group(x,u,e,shift,tri,r,js):
    L=np.sqrt(26*np.pi)*r
    s=1e6/(52*L**2)
    f,g=features(x,tri,r)
    y=x.copy()
    R=np.concatenate([u[:,:,None],g],axis=2)
    v=u.copy()
    ld=np.zeros(len(x))
    div=ld.copy()
    V=ewald(x,tri)
    out=[]
    for i in range(1,max(js)+1):
        d,H,T=tensor(tri)(y,v)
        J=np.eye(52)+H/8
        sg,ell=np.linalg.slogdet(J)
        assert (sg>0).all()
        ld+=ell
        inv=np.linalg.inv(J)
        div-=np.einsum('nij,nij->n',inv,T)/8
        R=inv@R
        v=mul(J,v)
        y+=d.reshape(y.shape)/8
        if i in js:
            energy=e+1e6*(ewald(y,tri)-V)/(26*L)+s*(div-dot(u,u)+dot(R[:,:,0],R[:,:,0]))
            B=R[:,:,1:]
            l=2*s*(np.einsum('ni,nij->nj',R[:,:,0],B)-np.einsum('ni,nij->nj',u,g))
            out.append((np.column_stack([ld-2*shift,energy]),l,s*(B.transpose(0,2,1)@B)))
    return f,out
def source(name):
    if name.startswith('tri'):
        raw=np.load(root/(name+'.npz'))
        a=np.load(root/(name+'_eval.npz'))
        return True,int(raw['r']),a['rows'],a['shift'],a['proposal'],raw['rates']
    a=np.load(root/'hold.npz' if name=='hold' else 'arc/'+name+'.npz')
    r={'metric':42,'dense':36}.get(name,50)
    from arc_path import shift
    x=positions(a['rows'].reshape(-1,106),26)[0]
    plan=locked('fresh' if name=='hold' else name)
    v=shift(x,plan['proposal'])
    if 'cap_shift' in plan:v+=a['cap']*plan['cap_shift']
    return False,r,a['rows'],v.reshape(24,80),a['proposal'],a['rates']
def generate(name,js=steps):
    cache.mkdir(exist_ok=True)
    tri,r,rows,sh,_,_=source(name)
    z=rows.reshape(-1,106)
    x,u=positions(z,26)
    data=[group(x[i:i+32],u[i:i+32],z[i:i+32,0],sh.ravel()[i:i+32],tri,r,js) for i in range(0,len(z),32)]
    f=np.vstack([z[0] for z in data])
    for i,m in enumerate(js):
        a,l,h=[np.vstack(v) for v in zip(*[t[1][i] for t in data])]
        np.savez(cache/f'{name}_{m}.npz',z=a.reshape(24,80,2),a=f,l=l,h=h)
    print(name,'bank ready',flush=True)
def bank(name,m):return list(np.load(cache/f'{name}_{m}.npz').values())
def vector(r,m,key):
    a=vec(m)[:10].copy()
    b=extrapolate(m)[:10]
    if key in ('spectral','fit'):a[:4]=b[:4]
    if key in ('pair','fit'):a[4:]=b[4:]
    a[4:]*=np.sqrt(r/50)
    return np.pad(a,(0,30))
def arms(name,js=steps):
    tri,r,*_=source(name)
    result={}
    for m in js:
        t=bank(name,m)
        if m<=8:
            for j in (4,8):result[f's{m}_{j}']=cost(*t,np.pad(spectral*j/8,(0,36)))
        else:
            for key in ['old','fit','pair','spectral']:
                result[f'{m}_{key}']=cost(*t,vector(r,m,key))
    np.savez_compressed(root/(name+'_arms.npz'),**result)
    return result
if __name__=='__main__':
    name=sys.argv[1]
    js=list(map(int,sys.argv[2:])) or steps
    generate(name,js)
    arms(name,js)
