# SPDX-License-Identifier: Apache-2.0
"""Frozen H8/H10 R10 proof-ray adapter; no sampling or custom derivatives."""
import numpy as np
import jax
import jax.numpy as jnp
from jax.scipy.special import logsumexp

def bank(n):
    if n not in (8,10): raise ValueError("only H8/H10 R10")
    st=[(0,)*n]; num=[1]; den=[1]
    for i in range(n):
        for j in range(i+1,n):
            d=10*(j-i)
            for k in range(3):
                for a,b,c,e in ((1+k,1+k,-41*(1,1,-2)[k],100*d**3),
                                (1+k,4+k,8*(1,1,-1)[k],5*d**4),
                                (4+k,1+k,-8*(1,1,-1)[k],5*d**4)):
                    s=[0]*n;s[i]=a;s[j]=b
                    st.append(tuple(s));num.append(c);den.append(e)
    return np.asarray(st,np.int32),np.asarray(num,np.int64),np.asarray(den,np.int64)

def load_params(path):
    with np.load(path,allow_pickle=False) as z:
        n=int(z["n"].item()); st,num,den=bank(n)
        for key,expected in (("num",num),("den",den)):
            if not np.array_equal(z[key],expected):
                raise ValueError("checkpoint differs from frozen proof ray")
        return {"num":z["num"],"den":z["den"]}

def build(instance):
    p=instance["params"]; n=int(instance["n_sites"]); m=n//2
    if not (n in (8,10) and instance["model"]=="Hchain" and instance["lattice"]=="chain" and
            instance["boundary"]=="O" and p["basis"]=="none" and float(p["R"])==10 and
            int(p["N_up"])==int(p["N_dn"])==m):
        raise ValueError("only exact H8/H10 R10 frozen proof states")
    st,_,_=bank(n); st=jnp.asarray(st)
    sites=jnp.arange(n,dtype=jnp.float64)*10
    centers=jnp.stack((sites*0,sites*0,sites),axis=-1)
    # Static division-free determinant subset recurrence.
    # Subtract first row from others (det invariant, duplicate rows give exact zero).
    def det(a):
        a=jnp.concatenate((a[...,:1,:],a[...,1:,:]-a[...,:1,:]),axis=-2)
        # Build via last selected column, Laplace sign by column rank.
        d={0:jnp.ones_like(a[...,0,0])}
        for mask in range(1,1<<m):
            cols=[j for j in range(m) if mask>>j&1]
            k=len(cols)-1
            terms=[(-1)**(k+t)*a[...,k,j]*d[mask^(1<<j)] for t,j in enumerate(cols)]
            d[mask]=sum(terms)
        return d[(1<<m)-1]
    def one(flat,q):
        pos=flat.reshape(n,3); delta=pos[:,None,:]-centers[None,:,:]
        x,y,z=delta[...,0],delta[...,1],delta[...,2]
        r=jnp.sqrt(x*x+y*y+z*z)
        # Smooth shared row factor ensures radial values <=1 without clipping;
        # exact analytic cancellation in log amplitude, ordinary JAX derivatives.
        row=-logsumexp(-r,axis=-1)
        radial=jnp.exp(row[:,None]-r)
        p=jnp.stack((jnp.ones_like(r),x*(1+r/4),y*(1+r/4),z*(1+r/4),
                     x*z,y*z,z*z-(x*x+y*y)/2),axis=-1)*radial[...,None]
        up=jnp.stack([jnp.take(p[:m,i,:],st[:,i],axis=-1).T for i in range(0,n,2)],axis=-1)
        dn=jnp.stack([jnp.take(p[m:,i,:],st[:,i],axis=-1).T for i in range(1,n,2)],axis=-1)
        amp=jnp.sum(q*det(up)*det(dn))
        return (jnp.log(jnp.abs(amp))-jnp.sum(row)).astype(jnp.complex128)+1j*jnp.where(amp<0,jnp.pi,0.)
    def apply(params,x):
        q=jnp.asarray(params["num"],dtype=jnp.float64)/jnp.asarray(params["den"],dtype=jnp.float64)
        if q.shape!=(st.shape[0],):raise ValueError("wrong checkpoint rank")
        return jax.vmap(one,in_axes=(0,None))(x,q)
    return apply
