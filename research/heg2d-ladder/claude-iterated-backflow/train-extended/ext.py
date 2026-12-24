"""ext.py: the state of model.py times optional extra terms (all zero at start), used to ask which kind of term is missing.
pwj, pwb: spin-resolved plane-wave pair and backflow terms up to |g|^2 <= gmax; am, ph, te: amplitude, phase and quadrupole factors of the orbitals
that depend on the shell of k (they act on the final coordinates); ud, ss: double excitations into the next shells, one number per symmetry orbit"""
from model import *
import itertools
def grid(R=8): return [v for v in itertools.product(range(-R,R+1),repeat=2)]
n2=lambda v:v[0]**2+v[1]**2
OPS=[lambda v,a=a,b=b,s=s:((a*v[1],b*v[0]) if s else (a*v[0],b*v[1])) for a in(1,-1) for b in(1,-1) for s in(0,1)]
def doubles(ns,nvs,gap):
    g=sorted(grid(),key=n2);occ=g[:ns];ef=n2(occ[-1]);vs=sorted({n2(v) for v in g if n2(v)>ef})[:nvs];vir=[v for v in g if n2(v) in vs];O=set(occ);V=set(vir)
    oi={v:i for i,v in enumerate(occ)};vi={v:i for i,v in enumerate(vir)};rows={'ud':{}, 'ss':{}}
    for h in occ:
        for k in occ:
            for p in vir:
                r=(h[0]+k[0]-p[0],h[1]+k[1]-p[1])
                if r not in V or n2(p)+n2(r)-n2(h)-n2(k)>gap: continue
                # ud: h up -> p, k down -> r ; orbit under D4 and spin exchange
                key=min(min((f(h),f(p),f(k),f(r)),(f(k),f(r),f(h),f(p))) for f in OPS);rows['ud'].setdefault(key,[]).append((oi[h],vi[p],oi[k],vi[r],1.))
                if h<k and p<r:
                    # same spin: the pair h,k -> p,r, antisymmetric; the sign goes with the order of h,k and of p,r
                    def can(f):
                        a,b,c,d=f(h),f(k),f(p),f(r);s=1
                        if a>b: a,b=b,a;s=-s
                        if c>d: c,d=d,c;s=-s
                        return (a,b,c,d),s
                    q=[can(f) for f in OPS];m=min(t[0] for t in q);sg={t[1] for t in q if t[0]==m}
                    if len(sg)==2: continue         # forbidden by symmetry
                    rows['ss'].setdefault(m,[]).append((oi[h],vi[p],oi[k],vi[r],float(sg.pop())))
    out={}
    for t in rows:
        ks=sorted(rows[t]);idx=np.array([r[:4]+(j,) for j,k in enumerate(ks) for r in rows[t][k]],int).T;w=np.array([r[4]/np.sqrt(len(rows[t][k])) for k in ks for r in rows[t][k]]);out[t]=(idx,w,len(ks))
    return np.array(occ,float),np.array(vir,float),out
class Ext(Model):
    def __init__(s,c,dt=jnp.float64,gmax=49,nvs=2,gap=8):
        super().__init__(c,dt);assert c.nup*2==c.n;s.u0=2*np.pi/c.L
        g=np.array([v for v in grid() if v>(0,0) and n2(v)<=gmax],float);v2=(g**2).sum(1).astype(int);st=sorted(set(v2));s.gg=jnp.asarray(g*s.u0,dt);s.gs=jnp.asarray([st.index(v) for v in v2]);s.ns=len(st)
        occ,vir,s.db=doubles(c.nup,nvs,gap);s.ko=jnp.asarray(occ*s.u0,dt);s.kv=jnp.asarray(vir*s.u0,dt);o2=(occ**2).sum(1).astype(int);so=sorted(set(o2));s.sh=jnp.asarray([so.index(v) for v in o2]);s.nsh=len(so)
    def body(s, p, x, extra):
        c = s.c; n = c.n; x = x.reshape(n, 2) / c.rs
        X = x; U = 0.; hprev = None; keep = []
        for l in range(c.layers):
            d = X[:, None] - X[None]; d = d - c.L * jax.lax.stop_gradient(jnp.round(d / c.L))
            r2 = jnp.sum(d * d, -1); r2 = jnp.where(s.off, r2, 1.)
            B = radial0(r2, s.Lc, c.K)                                       # n,n,K
            Bs = B * s.ms[..., None]; Bo = B * s.mo[..., None]
            if l == 0:
                r = jnp.sqrt(r2); cu = jnp.maximum(1 - r2 / s.Lc ** 2, 0.) ** 3
                U = U - 0.5 * jnp.sum(cu * (s.ms * c.rs / 3 * s.F[0] * jnp.exp(-r / s.F[0]) + s.mo * c.rs * s.F[1] * jnp.exp(-r / s.F[1])))
                ph = X @ s.G.T; C = jnp.cos(ph); S = jnp.sin(ph); rc = C.sum(0); rs_ = S.sum(0)
                U = U + jnp.sum(p['pw'][s.gi] * (rc ** 2 + rs_ ** 2)) / n
                xi = (S * rc - C * rs_) @ (s.G * (p['pwb'][s.gi] / n)[:, None])
            else: xi = 0.
            U = U + 0.5 * jnp.sum(Bs.sum((0, 1)) * p['u' if l == 0 else f'u{l}'][0] + Bo.sum((0, 1)) * p['u' if l == 0 else f'u{l}'][1])
            t1 = d[..., 0] ** 2 - d[..., 1] ** 2; t2 = 2 * d[..., 0] * d[..., 1]
            def contr(T): return jnp.einsum('ijk,ij->ik', Bs, T), jnp.einsum('ijk,ij->ik', Bo, T)
            s0 = Bs.sum(1), Bo.sum(1); vx = contr(d[..., 0]); vy = contr(d[..., 1]); ta = contr(t1); tb = contr(t2)
            app = lambda q, w: q[0] @ w[0] + q[1] @ w[1]
            ss = app(s0, p[f'ws{l}']); V = jnp.stack([app(vx, p[f'wv{l}']), app(vy, p[f'wv{l}'])], -1)       # n,Av,2
            T = jnp.stack([app(ta, p[f'wt{l}']), app(tb, p[f'wt{l}'])], -1)
            qv = jnp.sum((p[f'P{l}'] @ V) * (p[f'Q{l}'] @ V), -1); qt = jnp.sum((p[f'Pt{l}'] @ T) * (p[f'Qt{l}'] @ T), -1)
            a = p[f'X1{l}'] @ V; b = p[f'X2{l}'] @ V; t = p[f'X3{l}'] @ T
            qx = t[..., 0] * (a[..., 0] * b[..., 0] - a[..., 1] * b[..., 1]) + t[..., 1] * (a[..., 0] * b[..., 1] + a[..., 1] * b[..., 0])
            z = [ss, qv, qt, qx] + ([hprev] if l else [])
            h = jnp.tanh(jnp.concatenate(z, -1) @ p[f'W{l}'].T + p[f'b{l}'])
            U = U + jnp.sum(h @ p[f'uh{l}'])
            xi = xi + jnp.stack([app(vx, p[f'eta{l}'][..., None])[:, 0], app(vy, p[f'eta{l}'][..., None])[:, 0]], -1)
            g = h @ p[f'cv{l}'].T                                              # n,Av
            tt = jnp.einsum('at,nta->nat' if False else 'vt,ntb->nvb', p[f'ct{l}'], T)      # n,Av,2 : tensor per vector channel
            xi = xi + jnp.einsum('nv,nvb->nb', g, V)
            xi = xi + jnp.stack([jnp.sum(tt[..., 0] * V[..., 0] + tt[..., 1] * V[..., 1], 1), jnp.sum(tt[..., 1] * V[..., 0] - tt[..., 0] * V[..., 1], 1)], -1)
            X = X + cap(xi + extra if l == 0 else xi); hprev = h; keep.append((h, V, T))
        return U, X, [jnp.concatenate([k[j] for k in keep], 1) for j in range(3)]
    def zero(s): return dict(pwj=np.zeros((2,s.ns)),pwb2=np.zeros((2,s.ns)),am=np.zeros((s.nsh-1,2,s.c.K)),ph=np.zeros((s.nsh-1,2,s.c.K)),te=np.zeros((s.nsh-1,2,s.c.K)),ud=np.zeros(s.db['ud'][2]),ss=np.zeros(s.db['ss'][2]),hm=np.zeros((s.nsh-1,s.c.layers*s.c.H)),hv=np.zeros((s.nsh-1,s.c.layers*s.c.Av)),ht=np.zeros((s.nsh-1,s.c.layers*s.c.At)))
    def pre(s,q,x):
        """plane-wave terms on the bare coordinates: U and shift"""
        nu=s.c.nup;n=s.c.n;ph=x@s.gg.T;C=jnp.cos(ph);S=jnp.sin(ph);cu,cd,su,sd=C[:nu].sum(0),C[nu:].sum(0),S[:nu].sum(0),S[nu:].sum(0)
        a=q['pwj'][:,s.gs];U=jnp.sum(a[0]*(cu**2+su**2+cd**2+sd**2)+2*a[1]*(cu*cd+su*sd))/n
        b=q['pwb2'][:,s.gs]/n;up=jnp.arange(n)[:,None]<nu;rc=jnp.where(up,b[0]*cu+b[1]*cd,b[0]*cd+b[1]*cu);rs_=jnp.where(up,b[0]*su+b[1]*sd,b[0]*sd+b[1]*su)
        return U,(S*rc-C*rs_)@s.gg
    def dets(s,q,X,F):
        """log|determinants times doubles| in the final coordinates"""
        c=s.c;n=c.n;nu=c.nup;d=X[:,None]-X[None];d=d-c.L*jax.lax.stop_gradient(jnp.round(d/c.L));r2=jnp.where(s.off,jnp.sum(d*d,-1),1.);B=radial0(r2,s.Lc,c.K)
        w=lambda a:jnp.concatenate([jnp.zeros((1,)+a.shape[1:],a.dtype),a])[s.sh]             # shell 0 is the reference
        con=lambda T:jnp.stack([jnp.einsum('ijk,ij->ik',B*s.ms[...,None],T),jnp.einsum('ijk,ij->ik',B*s.mo[...,None],T)],1)      # n,2,K
        one=jnp.ones_like(r2);f=con(one)-jnp.mean(con(one),0);vx,vy,ta,tb=con(d[...,0]),con(d[...,1]),con(d[...,0]**2-d[...,1]**2),con(2*d[...,0]*d[...,1]);k=s.ko
        A=1+jnp.einsum('nsk,osk->no',f,w(q['am']))+jnp.einsum('nsk,osk->no',ta,w(q['te']))*(k[:,0]**2-k[:,1]**2)+jnp.einsum('nsk,osk->no',tb,w(q['te']))*2*k[:,0]*k[:,1]
        P=X@k.T+jnp.einsum('nsk,osk->no',vx,w(q['ph']))*k[:,0]+jnp.einsum('nsk,osk->no',vy,w(q['ph']))*k[:,1]
        h,Vv,Tt=F;A=A+h@w(q['hm']).T+(Tt[...,0]@w(q['ht']).T)*(k[:,0]**2-k[:,1]**2)+(Tt[...,1]@w(q['ht']).T)*2*k[:,0]*k[:,1];P=P+(Vv[...,0]@w(q['hv']).T)*k[:,0]+(Vv[...,1]@w(q['hv']).T)*k[:,1]
        M=A*jnp.exp(1j*P);V=jnp.exp(1j*(X@s.kv.T));la=0.;R=[]
        for t in (slice(0,nu),slice(nu,n)): sg,l=jnp.linalg.slogdet(M[t]);la=la+l;R.append(jnp.linalg.solve(M[t],V[t]))
        (i,a,j,b,o),wt,_=s.db['ud'];wt=jnp.asarray(wt,s.dt);co=1+jnp.sum(q['ud'][o]*wt*jnp.real(R[0][i,a]*R[1][j,b]))
        (i,a,j,b,o),wt,_=s.db['ss'];wt=jnp.asarray(wt,s.dt)
        for r in R: co=co+jnp.sum(q['ss'][o]*wt*jnp.real(r[i,a]*r[j,b]-r[i,b]*r[j,a]))
        return la+jnp.log(jnp.abs(co))
    def logext(s,p,q,x):
        """log|psi| with the extra terms; same as logpsi() when q is zero"""
        u,xi=s.pre(q,x.reshape(-1,2)/s.c.rs);U,X,F=s.body(p,x,xi);return U+u+s.dets(q,X,F)
