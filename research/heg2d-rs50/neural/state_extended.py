# SPDX-License-Identifier: Apache-2.0
"""Optimized, extended SJB candidate for QMBL HEG2D/square_26_P_13_13_50.
Source checkpoint: patunz/qmbl-heg2d (Apache-2.0), rs=30. This implementation uses
unit-cell coordinates, exact polynomial cusps, and Fourier structure factors.
"""
import numpy as np
import jax
import jax.numpy as jnp


def build(instance):
    p=instance['params']
    if (instance['model'],instance['lattice'],int(p['N_up']),int(p['N_dn']),float(p['rs']),p.get('twist','Gamma')) != ('HEG2D','square',13,13,50.,'Gamma'):
        raise ValueError('This checkpoint is specific to square_26_P_13_13_50, Gamma twist')
    n=26; L=np.sqrt(n*np.pi)*50
    k=jnp.asarray(2*np.pi*np.array([(0,1),(1,0),(1,-1),(1,1),(0,2),(2,0)],float))
    gs=[];shell=[]
    for a in range(-4,5):
        for b in range(-4,5):
            if a*a+b*b in (1,2,4,5,8,9,10,13) and (a>0 or (a==0 and b>0)):
                gs.append([a,b]);shell.append((1,2,4,5,8,9,10,13).index(a*a+b*b))
    g=jnp.asarray(2*np.pi*np.array(gs,float));shell=jnp.asarray(shell)
    offdiag=jnp.asarray(~np.eye(n,dtype=bool));cross=jnp.asarray((np.arange(n)[:,None]<13)!=(np.arange(n)[None,:]<13));iu=np.triu_indices(n,1)
    def cutoff(t,c):
        return jnp.where(t<1,(t-1)**3*jnp.sum(c*t[...,None]**jnp.arange(c.shape[-1]),axis=-1),0.)
    def one(params,x):
        x=x.reshape((n,2))/L;d=x[:,None,:]-x[None,:,:];d-=jnp.round(d)
        t=2*jnp.sqrt(jnp.where(offdiag,jnp.sum(d*d,axis=-1),1.))
        u=cutoff(t,jnp.where(cross[...,None],params['uc'][1],params['uc'][0]))
        eta=cutoff(t,jnp.where(cross[...,None],params['ec'][1],params['ec'][0]));eta=jnp.where(offdiag,eta,0.)
        F=jnp.sum(eta[...,None]*d,axis=1);y=x+F
        ph=x@g.T;rho2=jnp.sum(jnp.cos(ph),axis=0)**2+jnp.sum(jnp.sin(ph),axis=0)**2
        sp=jnp.where(jnp.arange(n)<13,1.,-1.)[:,None];rho_s2=jnp.sum(sp*jnp.cos(ph),axis=0)**2+jnp.sum(sp*jnp.sin(ph),axis=0)**2
        p=params['p'];log=jnp.sum(u[iu])+jnp.sum(p[shell]*(rho2-n))+jnp.sum(p[8+shell]*(rho_s2-n))+.5*p[16]*jnp.sum(F*F);sg=1.
        for ys in (y[:13],y[13:]):
            ph=ys@k.T;A=jnp.concatenate((jnp.ones((13,1)),jnp.cos(ph),jnp.sin(ph)),axis=1);s,l=jnp.linalg.slogdet(A);sg*=s;log+=l
        return sg,log
    return lambda params,x:jax.vmap(lambda xi:one(params,xi))(x)
