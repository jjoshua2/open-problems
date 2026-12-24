# SPDX-License-Identifier: Apache-2.0
"""26 balanced electrons, rs=5: SJB + capped spin-resolved three-body Jastrow (refit, Muse).
Base architecture transferred patunz SJB + explicit three-body (Grok Bot entry #130);
per-electron exponent capped 0.5*tanh(w/0.5), spin plane-wave term and two extra
three-body widths added, all parameters SR-refitted at target cell by Muse Spark 1.3.
Contract: build(instance)->apply_fn(params,x), x float64 (batch,52) bohr, (sign,log|psi|).
"""
import numpy as np, jax, jax.numpy as jnp
jax.config.update("jax_enable_x64", True)
def geometry(instance):
    p=instance["params"]; n_up,n_dn,rs=int(p["N_up"]),int(p["N_dn"]),float(p["rs"])
    return n_up,n_dn,np.sqrt((n_up+n_dn)*np.pi)*rs
def _closed_shell(ns,L):
    m=np.array([(a,b) for a in range(-8,9) for b in range(-8,9)]); e=np.sum(m**2,1)
    o=np.lexsort((m[:,1],m[:,0],e)); m=m[o]; occ=m[:ns]
    half=[v for v in occ if v[0]>0 or (v[0]==0 and v[1]>0)]
    return jnp.asarray(np.array(half,float)*(2*np.pi/L))
def _g_shells(L,ns=4):
    m=np.array([(a,b) for a in range(-6,7) for b in range(-6,7)]); e=np.sum(m**2,1)
    shells=sorted(set(e[e>0].tolist()))[:ns]
    return [jnp.asarray(m[e==s]*(2*np.pi/L)) for s in shells]
MS=(1,2,3,4,6); WS=(1.2,2.0,3.0,0.8,4.5)
def build(instance):
    n_up,n_dn,L=geometry(instance); n=n_up+n_dn; rs=float(instance["params"]["rs"]); Lc=L/2
    if (n_up,n_dn,rs)!=(13,13,5.0): raise ValueError("requires 26 balanced rs=5")
    K=_closed_shell(n_up,L); G=_g_shells(L)
    spin=np.array([0]*n_up+[1]*n_dn); SAME=jnp.asarray(spin[:,None]==spin[None,:]); DIFF=~SAME
    OFF=jnp.asarray(~np.eye(n,dtype=bool)); iu=np.triu_indices(n,1); sz=jnp.asarray(np.where(spin==0,1.0,-1.0))
    def poly_cut(r,c):
        pw=r[...,None]**jnp.arange(c.shape[-1])
        return jnp.where(r<Lc,(r-Lc)**3*jnp.sum(c*pw,-1),0.0)
    def u_coeffs(free,gamma):
        a1=(3*Lc**2*free[0]-gamma)/Lc**3
        return jnp.concatenate([free[:1],a1[None],free[1:]])
    def orbitals(y):
        ph=y@K.T
        return jnp.concatenate([jnp.ones((y.shape[0],1)),jnp.cos(ph),jnp.sin(ph)],1)
    def single(params,x):
        r=x.reshape(n,2); d=r[:,None,:]-r[None,:,:]; d=d-L*jnp.round(d/L); r2=jnp.sum(d**2,-1)
        dist=jnp.sqrt(r2+jnp.where(OFF,0.0,1.0))
        u=jnp.where(SAME,poly_cut(dist,u_coeffs(params["u_par"],1/3)),poly_cut(dist,u_coeffs(params["u_anti"],1.0)))
        J=jnp.sum(u[iu]); dp=d[iu]
        for s,g in enumerate(G):
            J=J+params["p"][s]*jnp.sum(jnp.cos(dp@g.T))
            ph=r@g.T; co,si=jnp.cos(ph),jnp.sin(ph)
            J=J+params["ps"][s]*0.5*(jnp.sum(jnp.sum(sz[:,None]*co,0)**2+jnp.sum(sz[:,None]*si,0)**2)-n*g.shape[0])
        eta=jnp.where(SAME,poly_cut(dist,params["eta_par"]),poly_cut(dist,params["eta_anti"]))
        eta=jnp.where(OFF,eta,0.0); y=r+jnp.sum(eta[...,None]*d,1)
        # three-body per-electron exponent, capped
        cut=jnp.where(OFF&(r2<Lc**2),(1-r2/Lc**2)**3,0.0); z=d[...,0]+1j*d[...,1]
        c3=params["c3"]; c3ext=params["c3ext"]; e=jnp.zeros(n)
        a=0
        for wfac in WS:
            w=wfac*rs; g=jnp.exp(-r2/(2*w*w))*cut; zw=z/w; pw={1:zw}; p=zw
            for m in range(2,7): p=p*zw; pw[m]=p
            for m in MS:
                t=g*pw[m]
                if a<15:
                    cb,cpp,caa,cpa=c3[a],c3[15+3*a],c3[16+3*a],c3[17+3*a]
                    eff=(cb+cpa,cpp-cpa,caa-cpa)
                else:
                    eff=(c3ext[(a-15)*3],c3ext[(a-15)*3+1],c3ext[(a-15)*3+2])
                for qq,mask in enumerate((OFF,SAME&OFF,DIFF)):
                    tt=jnp.where(mask,t,0.0); Zi=jnp.sum(tt,1)
                    f=-(jnp.abs(Zi)**2-jnp.sum(jnp.abs(tt)**2,1))/n
                    e=e+eff[qq]*f
                a+=1
        cap=params["tcap"]; J=J+jnp.sum(cap*jnp.tanh(e/cap))
        s1,l1=jnp.linalg.slogdet(orbitals(y[:n_up])); s2,l2=jnp.linalg.slogdet(orbitals(y[n_up:]))
        return s1*s2,J+l1+l2
    def apply_fn(params,x):
        params={k:jnp.asarray(v) for k,v in params.items()}
        return jax.vmap(lambda xi: single(params,xi))(x)
    return apply_fn
