# Apache-2.0. HEG2D square_42_P_21_21_20 upgraded state (Muse, AI-prepared).
# psi = patunz SJB (base params frozen) * exp(c3.F_spin3, refit) 
#       * exp(gate((F_ang30-center).t_ang)), gate s=2 with arcsinh in log form
#       log(z+sqrt(z^2+1)) for StableHLO export allowlist.
# Origins: patunz SJB (github.com/patunz/qmbl-heg2d @7ea9812, Apache-2.0);
# spin-resolved 3-body + ext families from Grok Bot PR #48/#43 formulas;
# angular pair/dipole/quadrupole block from Codex heg-periodic-fields 9c27f19 recipe;
# joint stochastic-reconfiguration refit by Muse. Not checked by a person.
import numpy as np, jax, jax.numpy as jnp
jax.config.update('jax_enable_x64', True)
N=42; NUP=21; RS=20.0; L=float(np.sqrt(N*np.pi)*RS); LC=L/2
SPIN=np.array([0]*NUP+[1]*NUP); SAME=jnp.asarray(SPIN[:,None]==SPIN[None,:])
OFF=jnp.asarray(~np.eye(N,dtype=bool)); IU=np.triu_indices(N,1)
def _shell(ns):
    m=np.array([(a,b) for a in range(-8,9) for b in range(-8,9)])
    e=np.sum(m**2,1); o=np.lexsort((m[:,1],m[:,0],e)); m=m[o]
    occ=m[:ns]; half=[v for v in occ if v[0]>0 or (v[0]==0 and v[1]>0)]
    return np.array(half,float).reshape(-1,2)*(2*np.pi/L)
KH=jnp.asarray(_shell(NUP))
def _gshells():
    m=np.array([(a,b) for a in range(-6,7) for b in range(-6,7)])
    e=np.sum(m**2,1); shells=sorted(set(e[e>0].tolist()))[:4]
    return [jnp.asarray(m[e==s]*(2*np.pi/L)) for s in shells]
GSH=_gshells()
def _poly(r,c):
    pw=r[...,None]**jnp.arange(c.shape[-1])
    return jnp.where(r<LC,(r-LC)**3*jnp.sum(c*pw,-1),0.0)
def _ucoeff(free,gamma):
    a1=(3*LC**2*free[0]-gamma)/LC**3
    return jnp.concatenate([free[:1],a1[None],free[1:]])
def _sat(m,wrs):
    u=2.0/wrs; return 3.0*np.exp(-0.5*u*u)*(u**m)
def _feats(d,r2):
    cut=jnp.where(OFF&(r2<LC**2),(1-r2/LC**2)**3,0.0); z=d[...,0]+1j*d[...,1]
    blind=[];spinr=[];gs=[];Zs={};Zt={};ts={}
    for iw,wrs in enumerate((1.2,2.0,3.0)):
        w=wrs*RS; g=jnp.exp(-r2/(2*w*w))*cut; gs.append(g); zw=z/w
        pw={};p=zw;pw[1]=p
        for m in range(2,7): p=p*zw; pw[m]=p
        for m in (1,2,3,4,6):
            t=g*pw[m]; Zi=jnp.sum(t,1); Zs[(iw,m)]=Zi
            Zt[(iw,m)]=Zi/jnp.sqrt(_sat(m,wrs)**2+jnp.abs(Zi)**2)
            blind.append(-(jnp.sum(jnp.abs(Zi)**2)-jnp.sum(jnp.abs(t)**2))/N)
            tp=jnp.where(SAME,t,0.0); ta=jnp.where(~SAME,t,0.0)
            Zp=jnp.sum(tp,1); Za=jnp.sum(ta,1)
            spinr.append(-(jnp.sum(jnp.abs(Zp)**2)-jnp.sum(jnp.abs(tp)**2))/N)
            spinr.append(-(jnp.sum(jnp.abs(Za)**2)-jnp.sum(jnp.abs(ta)**2))/N)
            spinr.append(-2.0*jnp.sum(jnp.real(Zp*jnp.conj(Za)))/N)
    c3=jnp.concatenate([jnp.stack(blind),jnp.stack(spinr)]); out=[]
    WS=(1.2,2.0,3.0)
    for i1,i2 in ((0,1),(0,2),(1,2)):
        g12=gs[i1]*gs[i2]; r2s=r2/(WS[i1]*RS*WS[i2]*RS); p2=jnp.ones_like(r2s); pm={}
        for m in range(1,7):
            p2=p2*r2s
            if m in (1,2,3,4,6): pm[m]=p2
        for m in (1,2,3,4,6):
            cross=jnp.sum(jnp.real(Zs[(i1,m)]*jnp.conj(Zs[(i2,m)])))
            out.append(-(cross-jnp.sum(g12*pm[m]))/(N*_sat(m,WS[i1])*_sat(m,WS[i2])))
    for iw in range(3):
        for m1,m2 in ((1,1),(1,2),(2,2),(2,4),(3,3)):
            out.append(-jnp.sum(jnp.real(Zt[(iw,m1)]*Zt[(iw,m2)]*jnp.conj(Zt[(iw,m1+m2)])))/N)
    for iw in range(3):
        for m in (1,2,3,4,6): out.append(-jnp.sum(jnp.abs(Zt[(iw,m)])**4)/N)
    return c3,jnp.stack(out)
def _angular(x):
    # x bohr; scaled coords rs units, R=3 rs, channels [h0,h1,s h0,s h1]
    Ls=np.sqrt(np.pi*N); r=(x/RS).reshape(N,2)
    d=r[:,None,:]-r[None,:,:]; d=d-Ls*jnp.round(d/Ls); u=d/3.0; t=jnp.sum(u**2,-1)
    s=jnp.asarray(np.where(SPIN[:,None]==SPIN[None,:],1.0,-1.0))
    mask=OFF&(t<1.0); h0=jnp.where(mask,(1-t)**3,0.0); hs=[h0]
    for k in range(4): hs.append(hs[-1]*(t-0.42))
    pair=[]
    for k in range(5): pair.append(jnp.sum(hs[k][IU]))
    for k in range(5): pair.append(jnp.sum((s*hs[k])[IU]))
    W=jnp.stack([hs[0],hs[1],s*hs[0],s*hs[1]],-1)
    rr=u
    b=jnp.einsum('ijk,ijd->ikd',W,rr); c=jnp.einsum('ijk,ijd,ije->ikde',W,rr,rr)
    out=list(pair)
    for l in (1,2):
        for k in range(4):
            for m in range(k+1):
                if l==1:
                    G=b[:,m][:,None,:]-W[:,:,m][...,None]*rr; V=jnp.sum(rr*G,axis=-1)
                else:
                    C=jnp.einsum('ide,ije->ijd',c[:,m],rr); c0=jnp.trace(c[:,m],axis1=1,axis2=2)
                    G=2*(C-c0[:,None,None]*rr/2-W[:,:,m][...,None]*rr*t[...,None]*0.5)
                    V=jnp.sum(rr*G,axis=-1)/2
                out.append(jnp.sum(W[:,:,k]*V))
    return jnp.stack(out)
def _gate(v,s=2.0):
    z=v/s; u=z/jnp.hypot(1.0,z)
    return s*(jnp.log(z+jnp.sqrt(z*z+1.0))+u**3/6.0+0.175*u**5)
def build(instance):
    p=instance['params']
    assert int(p['N_up'])==21 and int(p['N_dn'])==21 and float(p['rs'])==20.0
    def apply_fn(params,x):
        def one(xi):
            r=xi.reshape(N,2); d=r[:,None,:]-r[None,:,:]; d=d-L*jnp.round(d/L); r2=jnp.sum(d**2,-1)
            dist=jnp.sqrt(jnp.where(OFF,r2,1.0))
            u=jnp.where(SAME,_poly(dist,_ucoeff(params['u_par'],1/3)),_poly(dist,_ucoeff(params['u_anti'],1.0)))
            J=jnp.sum(u[IU]); dp=d[IU]
            for si,g in enumerate(GSH): J=J+params['p'][si]*jnp.sum(jnp.cos(dp@g.T))
            eta=jnp.where(SAME,_poly(dist,params['eta_par']),_poly(dist,params['eta_anti']))
            eta=jnp.where(OFF,eta,0.0); y=r+jnp.sum(eta[...,None]*d,axis=1)
            sign=1.0; la=J
            for ys in (y[:NUP],y[NUP:]):
                ph=ys@KH.T; orb=jnp.concatenate([jnp.ones((NUP,1)),jnp.cos(ph),jnp.sin(ph)],1)
                sgn,l=jnp.linalg.slogdet(orb); sign=sign*sgn; la=la+l
            c3f,extf=_feats(d,r2)
            la=la+params['c3']@c3f
            la=la+_gate((_angular(xi)-params['ang_center'])@params['ang'])
            return sign,la
        return jax.vmap(one)(x)
    return apply_fn
