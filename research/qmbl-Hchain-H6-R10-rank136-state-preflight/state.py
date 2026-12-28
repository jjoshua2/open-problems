# SPDX-License-Identifier: Apache-2.0
"""Frozen H6 R10 rank136 Slater-product ray, not a measured entry.
The coefficients are exact rational in the deterministic proof, rounded only
by FP64 evaluation. No fit, clipping, local energy, special derivative or sampler.
"""
import itertools
import numpy as np
import jax
import jax.numpy as jnp

def bank():
    st=[(0,)*6]; num=[1]; den=[1]
    for i in range(6):
        for j in range(i+1,6):
            d=10*(j-i)
            for k in range(3):
                for a,b,c,e in ((1+k,1+k,-41*(1,1,-2)[k],100*d**3),
                                (1+k,4+k,8*(1,1,-1)[k],5*d**4),
                                (4+k,1+k,-8*(1,1,-1)[k],5*d**4)):
                    s=[0]*6;s[i]=a;s[j]=b
                    st.append(tuple(s));num.append(c);den.append(e)
    return np.asarray(st,np.int32),np.asarray(num,np.int64),np.asarray(den,np.int64)

def load_params(path):
    with np.load(path,allow_pickle=False) as z:
        st,num,den=bank()
        for key,expected in (("num",num),("den",den)):
            if not np.array_equal(z[key],expected):
                raise ValueError("checkpoint differs from frozen proof ray")
        return {"num":z["num"],"den":z["den"]}

def build(instance):
    p=instance["params"]
    if not (instance["model"]=="Hchain" and instance["lattice"]=="chain" and
            int(instance["n_sites"])==6 and instance["boundary"]=="O" and
            p["basis"]=="none" and float(p["R"])==10 and
            int(p["N_up"])==int(p["N_dn"])==3):
        raise ValueError("only the exact H6 R10 frozen state")
    st,num,den=bank()
    st=jnp.asarray(st)
    sites=jnp.arange(6,dtype=jnp.float64)*10
    centers=jnp.stack((sites*0,sites*0,sites),axis=-1)
    def det3(a):
        u=a[...,0,:]; v=a[...,1,:]-u; w=a[...,2,:]-u
        return (u[...,0]*(v[...,1]*w[...,2]-v[...,2]*w[...,1])
               -u[...,1]*(v[...,0]*w[...,2]-v[...,2]*w[...,0])
               +u[...,2]*(v[...,0]*w[...,1]-v[...,1]*w[...,0]))
    def one(flat,q):
        pos=flat.reshape(6,3)
        delta=pos[:,None,:]-centers[None,:,:]
        x,y,z=delta[...,0],delta[...,1],delta[...,2]
        r=jnp.sqrt(x*x+y*y+z*z)
        # Smooth common row exponent; exact factoring, no derivative override.
        row=jnp.sqrt(1+jnp.sum((pos-jnp.array([0.,0.,25.]))**2,axis=-1))
        radial=jnp.exp(row[:,None]-r)
        p=jnp.stack((jnp.ones_like(r),x*(1+r/4),y*(1+r/4),z*(1+r/4),
                     x*z,y*z,z*z-(x*x+y*y)/2),axis=-1)*radial[...,None]
        up=jnp.stack([jnp.take(p[:3,i,:],st[:,i],axis=-1).T for i in (0,2,4)],axis=-1)
        dn=jnp.stack([jnp.take(p[3:,i,:],st[:,i],axis=-1).T for i in (1,3,5)],axis=-1)
        amp=jnp.sum(q*det3(up)*det3(dn))
        return (jnp.log(jnp.abs(amp))-jnp.sum(row)).astype(jnp.complex128)+1j*jnp.where(amp<0,jnp.pi,0.)
    def apply(params,x):
        q=jnp.asarray(params['num'],dtype=jnp.float64)/jnp.asarray(params['den'],dtype=jnp.float64)
        return jax.vmap(one,in_axes=(0,None))(x,q)
    return apply
