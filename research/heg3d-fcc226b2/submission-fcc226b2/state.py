# SPDX-License-Identifier: Apache-2.0
"""226 balanced electrons (113+113), fcc primitive cell, rs=2:
Slater-Jastrow-backflow, 36-param patunz form (u_par,u_anti,eta_par,
eta_anti: 8 poly terms each, 3D Kato cusps 1/4 par, 1/2 anti; p: 4
reciprocal-lattice G-shell plane-wave Jastrow). No c3 term.
Radial cutoff LC=6.514446 bohr (absolute transfer from sc66 rs=2);
fractional-coordinate minimum image (frac-boundary plane distance
6.903 > LC, so u/eta smooth periodic). Occupied 113/spin closed shell,
inversion symmetric => real [1,cos,sin] determinant.
Contract: build(instance)->apply_fn(params,x), x float64 (batch,678)
bohr, N_up first; returns (sign,log|psi|). Requires JAX x64.
Prepared by Muse Spark via Muse at account owner's direction.
"""
import numpy as np
import jax
import jax.numpy as jnp

LC = ((66*4*np.pi/3)**(1/3))*2/2

def geometry(instance):
    if instance["model"] != "HEG3D" or instance["lattice"] != "fcc":
        raise ValueError("HEG3D fcc only")
    p = instance["params"]
    if p.get("twist", "Gamma") != "Gamma":
        raise ValueError("Gamma twist only")
    n_up, n_dn, rs = int(p["N_up"]), int(p["N_dn"]), float(p["rs"])
    if (n_up, n_dn, rs) != (113, 113, 2.0):
        raise ValueError("fitted for fcc 113+113 rs=2 only")
    n = n_up+n_dn
    om = n*4*np.pi/3*rs**3
    a = (4*om)**(1/3)
    A = 0.5*a*np.array([[0.,1,1],[1,0,1],[1,1,0]])
    return n_up, n_dn, A

def _lattice(B, nmax):
    idx = np.array([[i,j,k] for i in range(-nmax,nmax+1)
                    for j in range(-nmax,nmax+1) for k in range(-nmax,nmax+1)], float)
    return idx @ B

def build(instance):
    n_up, n_dn, A = geometry(instance)
    n = n_up+n_dn
    Ainv = np.linalg.inv(A)
    Bmat = 2*np.pi*Ainv.T
    G = _lattice(Bmat, 6); k2 = np.sum(G*G,1)
    order = np.argsort(k2, kind="stable"); G = G[order]
    occ = G[:n_up]
    half = [v for v in occ if tuple(np.round(v,9)) > (0.,0.,0.)]
    assert 1+2*len(half) == n_up
    kh = jnp.asarray(np.array(half))
    G4 = _lattice(Bmat, 4); k24 = np.sum(G4*G4,1)
    shells = sorted(set(np.round(k24[k24>1e-12],10).tolist()))[:4]
    gsh = [jnp.asarray(G4[np.abs(k24-s)<1e-9]) for s in shells]
    Ainv_j = jnp.asarray(Ainv); A_j = jnp.asarray(A)
    spin = np.array([0]*n_up+[1]*n_dn)
    same = jnp.asarray(spin[:,None]==spin[None,:])
    off = jnp.asarray(~np.eye(n,dtype=bool))
    iu = np.triu_indices(n,1)

    def poly_eval(r, coeffs):
        val = jnp.zeros_like(r)+coeffs[-1]
        for l in range(coeffs.shape[-1]-2,-1,-1):
            val = val*r+coeffs[l]
        return jnp.where(r<LC,(r-LC)**3*val,0.0)
    def u_full(free, gamma):
        a1 = (3.0*LC**2*free[0]-gamma)/LC**3
        return jnp.concatenate([free[:1],a1[None],free[1:]])
    def single(params,x):
        r = x.reshape(n,3)
        f = r @ Ainv_j
        df = f[:,None,:]-f[None,:,:]
        df = df-jnp.round(df)
        d = df @ A_j
        r2 = jnp.sum(d*d,-1)
        dist = jnp.sqrt(jnp.where(off,r2,1.0))
        u = jnp.where(same,poly_eval(dist,u_full(params["u_par"],0.25)),
                      poly_eval(dist,u_full(params["u_anti"],0.5)))
        logabs = jnp.sum(u[iu])
        dp = d[iu]
        for s,g in enumerate(gsh):
            logabs = logabs+params["p"][s]*jnp.sum(jnp.cos(dp@g.T))
        eta = jnp.where(same,poly_eval(dist,params["eta_par"]),
                        poly_eval(dist,params["eta_anti"]))
        eta = jnp.where(off,eta,0.0)
        y = r+jnp.sum(eta[...,None]*d,axis=1)
        sign = 1.0
        for ys in (y[:n_up],y[n_up:]):
            ph = ys@kh.T
            m = jnp.concatenate([jnp.ones((ys.shape[0],1)),jnp.cos(ph),jnp.sin(ph)],axis=1)
            s,la = jnp.linalg.slogdet(m)
            sign,logabs = sign*s,logabs+la
        return sign,logabs
    def apply_fn(params,x):
        return jax.vmap(lambda xi: single(params,xi))(x)
    return apply_fn
