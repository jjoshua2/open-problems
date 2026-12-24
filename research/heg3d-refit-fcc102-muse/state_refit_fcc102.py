# SPDX-License-Identifier: Apache-2.0
"""102 balanced electrons (51+51), fcc primitive cell, rs=2:
Slater-Jastrow-backflow 36-param patunz form (u_par,u_anti,eta_par,
eta_anti: 8 poly terms each, 3D Kato cusps 1/4 par, 1/2 anti; p: 4
reciprocal-lattice G-shell plane-wave Jastrow) plus bounded
three-electron crowding term sum_i 0.5*tanh(w_i/0.5),
w_i=sum_k alpha_k Phi_k(i),
Phi_{ell,s}(i)=((sum_{j in s,j!=i} g_ell(r_ij))^2-sum_j g_ell(r_ij)^2)/10,
g_ell(r)=exp(-(r/ell)^2)*(1-(r/LC)^2)^3 for r<LC else 0,
ell in (1,2,4) bohr, s in (same,opposite) spin.
Radial cutoff LC=6.514446 bohr; fractional-coordinate minimum image.
Occupied 51/spin closed shell, inversion symmetric => real
[1,cos,sin] determinant.
Contract: build(instance)->apply_fn(params,x), x float64 (batch,306)
bohr, N_up first; returns (sign,log|psi|). Requires JAX x64.
Prepared by Muse Spark via Muse at account owner's direction.
"""
import numpy as np
import jax
import jax.numpy as jnp

LC = ((66*4*np.pi/3)**(1/3))*2/2
ELLS = (1.0, 2.0, 4.0)

def geometry(instance):
    if instance["model"] != "HEG3D" or instance["lattice"] != "fcc":
        raise ValueError("HEG3D fcc only")
    p = instance["params"]
    if p.get("twist", "Gamma") != "Gamma":
        raise ValueError("Gamma twist only")
    n_up, n_dn, rs = int(p["N_up"]), int(p["N_dn"]), float(p["rs"])
    if (n_up, n_dn, rs) != (51, 51, 2.0):
        raise ValueError("fitted for fcc 51+51 rs=2 only")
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
        # bounded three-electron crowding term
        phis = []
        for ell in ELLS:
            gg = jnp.where((dist<LC)&off,
                           jnp.exp(-(dist/ell)**2)*(1-(dist/LC)**2)**3, 0.0)
            for mask in (same, ~same):
                gm = jnp.where(mask, gg, 0.0)
                c = jnp.sum(gm,1)
                phis.append((c*c-jnp.sum(gm*gm,1))/10.0)
        phi = jnp.stack(phis,axis=1)
        w = phi @ params["alpha"]
        logabs = logabs + jnp.sum(0.5*jnp.tanh(w/0.5))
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
