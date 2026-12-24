"""lapx.py: hand-written value, gradient and Laplacian for the extended state of ext.py (real orbitals)"""
from ext import *
def realpairs(ns_set):
    """order of real orbitals for a set closed under v -> -v: [const], then cos, sin of each half vector"""
    half=[v for v in ns_set if v>(0,0)];z=(0,0) in ns_set;return half,z
def cmap(vs):
    """complex orbital v as a combination of real ones: list of (index, coefficient)"""
    half,z=realpairs(vs);o=1 if z else 0;h=len(half);out=[]
    for v in vs:
        if v==(0,0): out.append([(0,1.)]);continue
        s=1 if v>(0,0) else -1;j=half.index((v[0]*s,v[1]*s));out.append([(o+j,1.),(o+h+j,1j*s)])
    return half,out
def cinv(vs):
    """real orbital p as a combination of complex ones, indexed by complex orbital: list for each complex i of (p, C^-1[i,p])"""
    half,z=realpairs(vs);o=1 if z else 0;h=len(half);out=[]
    for v in vs:       # Phi_c = Phi_r C  -> C^-1[i,p]: cos_p=(e+ + e-)/2, sin_p=(e+ - e-)/2i
        if v==(0,0): out.append([(0,1.)]);continue
        s=1 if v>(0,0) else -1;j=half.index((v[0]*s,v[1]*s));out.append([(o+j,.5),(o+h+j,-.5j*s)])
    return out
def real_terms(occ,vir,idx,w,n,anti):
    from collections import defaultdict
    ci=cinv(occ);_,cv=cmap(vir);D=defaultdict(float)
    for (i,a,j,b,o),wt in zip(idx.T,w):
        for (a_,b_,sg) in ([(a,b,1.),(b,a,-1.)] if anti else [(a,b,1.)]):
            for p,x in ci[i]:
                for q,y in cv[a_]:
                    for r,z in ci[j]:
                        for t,u in cv[b_]:
                            c=(x*y*z*u).real*sg*wt
                            if abs(c)>1e-12: 
                                k=(p,q,r,t)
                                if anti and (r,t)<(p,q): k=(r,t,p,q)
                                D[k+(o,)]+=c
    it=[(k,v) for k,v in D.items() if abs(v)>1e-10];return np.array([k for k,_ in it],int).T,np.array([v for _,v in it])
class LX(Ext):
    def __init__(s,c,dt=jnp.float64,groups=('hm','hv','ht','ud'),**kw):
        super().__init__(c,dt,**kw);s.groups=groups;L=s.u0;occ=[tuple(int(round(z)) for z in v) for v in np.asarray(s.ko,float)/L];vir=[tuple(int(round(z)) for z in v) for v in np.asarray(s.kv,float)/L]
        half,_=realpairs(occ);s.kh=jnp.asarray(np.array(half,float)*L,dt);v2=[n2(v) for v in half];lev=sorted(set(n2(v) for v in occ));s.shh=jnp.asarray([lev.index(v)-1 for v in v2]);hv_,_=realpairs(vir);s.kvh=jnp.asarray(np.array(hv_,float)*L,dt)
        s.T={k:real_terms(occ,vir,*s.db[k][:2],s.db[k][2],k=='ss') for k in('ud','ss')};print('real terms',{k:s.T[k][0].shape[1] for k in s.T},flush=True)
    def lapbody(s, p, x):
        """returns log|psi|, grad (2n,) and laplacian of log|psi| in units of 1/rs"""
        c = s.c; n = c.n; D = 2 * n; x = x.reshape(n, 2) / c.rs
        X = x; J = None; LX = jnp.zeros((n, 2)); U = 0.; gU = jnp.zeros(D); lU = 0.; hprev = None; keep = []
        ii = jnp.arange(n)
        for l in range(c.layers):
            d = X[:, None] - X[None]; d = d - c.L * jnp.round(d / c.L)
            r2 = jnp.where(s.off, jnp.sum(d * d, -1), 1.); r = jnp.sqrt(r2)
            f0, f1, f2 = radial(r, s.Lc, c.K)                                    # f, f'/r, f''
            ff2 = (f2 - f1) / r2[..., None]                                       # Hess f = f1 I + ff2 d d
            sel = lambda f, w: jnp.where(s.same[..., None], f @ w[0], f @ w[1]) * s.off[..., None]
            # scalar channels: As + 1 (pair jastrow, weight 1/2) ; vector channels Av + 1 (eta)
            wu = p['u' if l == 0 else f'u{l}'] * 0.5
            Ws = jnp.concatenate([p[f'ws{l}'], wu[..., None]], -1); Wv = jnp.concatenate([p[f'wv{l}'], p[f'eta{l}'][..., None]], -1); Wt = p[f'wt{l}']
            ns_, nv, nt = c.As + 1, c.Av + 1, c.At
            Wall = jnp.concatenate([Ws, Wv, Wt], -1)
            a0 = sel(f0, Wall); a1 = sel(f1, Wall); a2 = sel(ff2, Wall)
            if l == 0:
                q = [jnp.where(s.same, u, v) * s.off * 0.5 for u, v in zip(cuspf(r, s.F[0], c.rs / 3, s.Lc), cuspf(r, s.F[1], c.rs, s.Lc))]
                k = c.As
                a0 = a0.at[..., k].add(q[0]); a1 = a1.at[..., k].add(q[1]); a2 = a2.at[..., k].add((q[2] - q[1]) / r2)
            dx, dy = d[..., 0:1], d[..., 1:2]
            def split(a): return a[..., :ns_], a[..., ns_:ns_ + nv], a[..., ns_ + nv:]
            s0, v0, t0 = split(a0); s1, v1, t1 = split(a1); s2, v2, t2 = split(a2)
            x2, y2, xy = dx * dx, dy * dy, dx * dy
            # value, gx, gy, hxx, hyy, hxy(sym) for each channel component
            q1, q2 = x2 - y2, 2 * xy
            val = jnp.concatenate([s0, v0 * dx, v0 * dy, t0 * q1, t0 * q2], -1)
            gx = jnp.concatenate([s1 * dx, v1 * x2 + v0, v1 * xy, t1 * dx * q1 + 2 * t0 * dx, t1 * dx * q2 + 2 * t0 * dy], -1)
            gy = jnp.concatenate([s1 * dy, v1 * xy, v1 * y2 + v0, t1 * dy * q1 - 2 * t0 * dy, t1 * dy * q2 + 2 * t0 * dx], -1)
            hxx = jnp.concatenate([s1 + s2 * x2, v2 * x2 * dx + 3 * v1 * dx, v2 * x2 * dy + v1 * dy,
                                   (t1 + t2 * x2) * q1 + 4 * t1 * x2 + 2 * t0, (t1 + t2 * x2) * q2 + 4 * t1 * xy], -1)
            hyy = jnp.concatenate([s1 + s2 * y2, v2 * y2 * dx + v1 * dx, v2 * y2 * dy + 3 * v1 * dy,
                                   (t1 + t2 * y2) * q1 - 4 * t1 * y2 - 2 * t0, (t1 + t2 * y2) * q2 + 4 * t1 * xy], -1)
            F = val.sum(1); C = F.shape[-1]                                       # n, C
            if l == 0:
                # J = identity: gradients sit in place, Gram terms collapse to 2 * laplacian
                Bm = -jnp.stack([gx, gy], -1)                                   # i, j, C, 2
                Bm = Bm.at[ii, ii].add(jnp.stack([gx.sum(1), gy.sum(1)], -1))
                JF = Bm.transpose(0, 2, 1, 3).reshape(n, C, D)
                LF = 2 * (hxx + hyy).sum(1)
            else:
                hxy = jnp.concatenate([s2 * xy, v2 * x2 * dy + v1 * dy, v2 * xy * dy + v1 * dx,
                                       t2 * xy * q1, t2 * xy * q2 + 2 * t1 * (x2 + y2) + 2 * t0], -1)
                Jm = J.reshape(D, D); Gm = (Jm @ Jm.T).reshape(n, 2, n, 2).transpose(0, 2, 1, 3)    # i,j,a,b
                gd = Gm[ii, ii]                                                 # n,2,2
                gp = gd[:, None] + gd[None] - Gm - Gm.transpose(0, 1, 3, 2)     # sym in a,b combined with ij->ji
                Bm = -jnp.stack([gx, gy], -1)
                Bm = Bm.at[ii, ii].add(jnp.stack([gx.sum(1), gy.sum(1)], -1))
                B2 = Bm.transpose(0, 2, 1, 3).reshape(n * C, D)
                JF = (B2 @ Jm).reshape(n, C, D)
                LF = (B2 @ LX.reshape(D)).reshape(n, C) + (hxx * gp[..., 0, 0, None] + hyy * gp[..., 1, 1, None] + hxy * (gp[..., 0, 1] + gp[..., 1, 0])[..., None]).sum(1)
            nS, a_ = c.As, ns_
            U = U + F[:, nS].sum(); gU = gU + JF[:, nS].sum(0); lU = lU + LF[:, nS].sum()
            tri = lambda lo, hi: (F[:, lo:hi], JF[:, lo:hi], LF[:, lo:hi])
            S_ = tri(0, nS); Vx = tri(a_, a_ + c.Av); Ex = tri(a_ + c.Av, a_ + nv); Vy = tri(a_ + nv, a_ + nv + c.Av); Ey = tri(a_ + nv + c.Av, a_ + 2 * nv)
            o = a_ + 2 * nv; T1 = tri(o, o + nt); T2 = tri(o + nt, o + 2 * nt)
            lin = lambda M, t: (t[0] @ M.T, jnp.einsum('mv,nvk->nmk', M, t[1]), t[2] @ M.T)
            mul = lambda u, v: (u[0] * v[0], u[0][..., None] * v[1] + v[0][..., None] * u[1], u[0] * v[2] + v[0] * u[2] + 2 * jnp.sum(u[1] * v[1], -1))
            add = lambda *t: tuple(sum(q) for q in zip(*t)); neg = lambda t: tuple(-q for q in t)
            P, Q = p[f'P{l}'], p[f'Q{l}']; qv = add(mul(lin(P, Vx), lin(Q, Vx)), mul(lin(P, Vy), lin(Q, Vy)))
            P, Q = p[f'Pt{l}'], p[f'Qt{l}']; qt = add(mul(lin(P, T1), lin(Q, T1)), mul(lin(P, T2), lin(Q, T2)))
            X1, X2, X3 = p[f'X1{l}'], p[f'X2{l}'], p[f'X3{l}']
            ax, ay, bx, by = lin(X1, Vx), lin(X1, Vy), lin(X2, Vx), lin(X2, Vy)
            qx = add(mul(lin(X3, T1), add(mul(ax, bx), neg(mul(ay, by)))), mul(lin(X3, T2), add(mul(ax, by), mul(ay, bx))))
            z = [S_, qv, qt, qx] + ([hprev] if l else [])
            z = tuple(jnp.concatenate(q, 1) for q in zip(*z)); z = lin(p[f'W{l}'], z)
            h = jnp.tanh(z[0] + p[f'b{l}']); h1 = 1 - h * h
            h = (h, h1[..., None] * z[1], h1 * z[2] - 2 * h * h1 * jnp.sum(z[1] ** 2, -1))
            w = p[f'uh{l}']; U = U + (h[0] @ w).sum(); gU = gU + w @ h[1].sum(0); lU = lU + (h[2] @ w).sum()
            g = lin(p[f'cv{l}'], h); t1_, t2_ = lin(p[f'ct{l}'], T1), lin(p[f'ct{l}'], T2)
            red = lambda t: tuple(q.sum(1) for q in t)
            xx = add(red(Ex), red(mul(add(g, t1_), Vx)), red(mul(t2_, Vy)))
            yy = add(red(Ey), red(mul(add(g, neg(t1_)), Vy)), red(mul(t2_, Vx)))
            xi = tuple(jnp.stack(q, 1) for q in zip(xx, yy))
            if l == 0:                                                        # plane waves act on bare coordinates
                G = s.G; ph = X @ G.T; Co = jnp.cos(ph); Si = jnp.sin(ph); rc = Co.sum(0); rs_ = Si.sum(0); g2 = jnp.sum(G * G, 1)
                pw = p['pw'][s.gi] / n; U = U + jnp.sum(pw * (rc ** 2 + rs_ ** 2))
                gU = gU + (2 * (Co * rs_ - Si * rc) * pw @ G).reshape(-1)
                lU = lU + jnp.sum(pw * g2 * (2 * n - 2 * (rc ** 2 + rs_ ** 2)))
                Gb = G * (p['pwb'][s.gi] / n)[:, None]
                v = (Si * rc - Co * rs_) @ Gb                                 # xi_i = sum_G Gb sin(G(x_i - x_j)) over j
                cc = Co[:, None] * Co[None] + Si[:, None] * Si[None]          # cos G(x_i-x_j) i,j,G
                M = jnp.einsum('ijg,ga,gb->iajb', -cc, Gb, G)
                M = M.at[ii, :, ii, :].add(jnp.einsum('ig,ga,gb->iab', Co * rc + Si * rs_, Gb, G))
                xi = (xi[0] + v, xi[1] + M.reshape(n, 2, D), xi[2] - 2 * (Si * rc - Co * rs_) @ (Gb * g2[:, None]))
                xi = cap3(xi); X = X + xi[0]; J = jnp.eye(D).reshape(n, 2, D) + xi[1]; LX = xi[2]
            else: xi = cap3(xi); X = X + xi[0]; J = J + xi[1]; LX = LX + xi[2]
            hprev = h; pr = lambda u, v: tuple(jnp.stack(q, 2) for q in zip(u, v)); keep.append((h, pr(Vx, Vy), pr(T1, T2)))
        ct = lambda i: [jnp.concatenate([k[j][i] for k in keep], 1) for j in range(3)]
        return X, J, LX, U, gU, lU, ct(0), ct(1), ct(2)
    def fields(s,q,F):
        """orbital fields per occupied half vector: (A-1), quadrupole and shift, from the stage features F=(h,V,T); linear, so also used for derivatives"""
        h,V,T=F;k=s.kh;sh=s.shh;g=lambda n:q[n][sh].T
        a=h@g('hm')+(T[...,0]@g('ht'))*(k[:,0]**2-k[:,1]**2)+(T[...,1]@g('ht'))*2*k[:,0]*k[:,1];return a,(V[...,0]@g('hv'))*k[:,0]+(V[...,1]@g('hv'))*k[:,1]
    def detv(s,q,X,F):
        """value, real orbitals"""
        nu=s.c.nup;a,z=s.fields(q,F);A=1+a;P=X@s.kh.T+z;one=jnp.ones((X.shape[0],1),X.dtype);M=jnp.concatenate([one,A*jnp.cos(P),A*jnp.sin(P)],1);Q=X@s.kvh.T;V=jnp.concatenate([jnp.cos(Q),jnp.sin(Q)],1);sg,la,R=1.,0.,[]
        for t in (slice(0,nu),slice(nu,s.c.n)): u,l=jnp.linalg.slogdet(M[t]);sg=sg*u;la=la+l;R.append(jnp.linalg.solve(M[t],V[t]))
        co=1.
        (i,a,j,b,o),w=s.T['ud'];co=co+jnp.sum(q['ud'][o]*jnp.asarray(w,s.dt)*R[0][i,a]*R[1][j,b])
        (i,a,j,b,o),w=s.T['ss']
        for r in (R if 'ss' in s.groups else []): co=co+jnp.sum(q['ss'][o]*jnp.asarray(w,s.dt)*r[i,a]*r[j,b])
        return sg*jnp.sign(co),la+jnp.log(jnp.abs(co))
    def logpsix(s,p,q,x):
        U,X,F=s.body(p,x,jnp.zeros((s.c.n,2),s.dt));sg,la=s.detv(q,X,F);return sg,U+la
    def lapx(s,p,q,x):
        X,J,L_,U,gU,lU,F,dF,lF=s.lapbody(p,x);n=s.c.n;nu=s.c.nup;D=2*n;k=s.kh;sh=s.shh
        g=lambda m:q[m][sh].T;c1=k[:,0]**2-k[:,1]**2;c2=2*k[:,0]*k[:,1]
        a,z=s.fields(q,F);la_,lz=s.fields(q,lF);dh,dV,dT=dF                                   # dh n,C,D ; dV n,C,2,D ; dT n,C,2,D
        e=lambda T,w,c:jnp.einsum('icd,co->iod',T,w)*c[:,None]
        da=e(dh,g('hm'),jnp.ones_like(c1))+e(dT[:,:,0],g('ht'),c1)+e(dT[:,:,1],g('ht'),c2);dP=jnp.einsum('iad,oa->iod',J,k)+e(dV[:,:,0],g('hv'),k[:,0])+e(dV[:,:,1],g('hv'),k[:,1])
        A=1+a;P=X@k.T+z;lP=L_@k.T+lz;C,S=jnp.cos(P),jnp.sin(P);one=jnp.ones((n,1));z1=jnp.zeros((n,1));zd=jnp.zeros((n,1,D));aP=jnp.sum(da*dP,-1);PP=jnp.sum(dP*dP,-1)
        M=jnp.concatenate([one,A*C,A*S],1);dM=jnp.concatenate([zd,C[...,None]*da-(A*S)[...,None]*dP,S[...,None]*da+(A*C)[...,None]*dP],1)
        re=la_-A*PP;im=2*aP+A*lP;lM=jnp.concatenate([z1,C*re-S*im,S*re+C*im],1)
        kv=s.kvh;Q=X@kv.T;dQ=jnp.einsum('iad,oa->iod',J,kv);lQ=L_@kv.T;QQ=jnp.sum(dQ*dQ,-1);C,S=jnp.cos(Q),jnp.sin(Q);V=jnp.concatenate([C,S],1);dV_=jnp.concatenate([-S[...,None]*dQ,C[...,None]*dQ],1);lV=jnp.concatenate([-C*QQ-S*lQ,-S*QQ+C*lQ],1)
        sg,la,gr,lp=1.,U,gU,lU;R=[]
        for t in (slice(0,nu),slice(nu,n)):
            u,l=jnp.linalg.slogdet(M[t]);W=jnp.linalg.inv(M[t]);sg=sg*u;la=la+l;ns=nu
            B=(W@dM[t].reshape(ns,-1)).reshape(ns,ns,D);r=W@V[t]
            gr=gr+jnp.einsum('iid->d',B);lp=lp+jnp.sum(W.T*lM[t])-jnp.sum(B*B.transpose(1,0,2))
            # dR = W dV - B R
            dR=(W@dV_[t].reshape(ns,-1)).reshape(ns,-1,D)-jnp.einsum('ijd,ja->iad',B,r);lR=W@(lV[t]-lM[t]@r)-2*jnp.einsum('ijd,jad->ia',B,dR);R.append((r,dR,lR))
        co=1.;dc=jnp.zeros(D);lc=0.
        for t,a_,b_ in ((('ud',0,1),('ss',0,0),('ss',1,1)) if 'ss' in s.groups else (('ud',0,1),)):
            (i,a,j,b,o),w=s.T[t];w=q[t][o]*w;(r,dr,lr),(r2,dr2,lr2)=R[a_],R[b_];na,nv=r.shape
            T=jnp.zeros((na*nv,na*nv)).at[i*nv+a,j*nv+b].add(w);y=r.reshape(-1);y2=r2.reshape(-1);d1=dr.reshape(-1,D);d2=dr2.reshape(-1,D);u=T@y2;v=y@T
            co=co+y@u;dc=dc+u@d1+v@d2;lc=lc+u@lr.reshape(-1)+v@lr2.reshape(-1)+2*jnp.sum((T.T@d1)*d2)
        dc=dc/co;return la+jnp.log(jnp.abs(co)),gr+dc,lp+lc/co-dc@dc
class ModelX(LX):
    """the extended state with one parameter dictionary, for the trainer"""
    def logpsi(s,p,x): return s.logpsix(p,p,x)
    def lap(s,p,x): return s.lapx(p,p,x)
    def extra(s): z=s.zero();return {k:z[k] for k in s.groups}
