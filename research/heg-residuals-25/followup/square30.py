
# Apache-2.0. HEG2D square_21_P_21_0_30 upgraded state (Muse, AI-prepared, not checked by a person).
# psi = patunz SJB base (frozen) * exp(c3.F_c3 + cext.F_ext) * exp(gate((F_ang30-center).t_ang))
# Slater determinants retained.
# gate s=2, arcsinh in log form log(z+sqrt(z^2+1)) for StableHLO export allowlist.
# Origins: patunz SJB (github.com/patunz/qmbl-heg2d @7ea9812, Apache-2.0); 3-body/ext Jastrow
# families from Grok Bot queued entry formulas; angular pair/dipole/quadrupole block from
# Codex heg-periodic-fields 9c27f19 recipe; joint SR refit by Muse.
import numpy as np, jax, jax.numpy as jnp
jax.config.update('jax_enable_x64', True)
N=21; NUP=21; RS=30.0; C3KIND='blind'; AGP=False
L=float(np.sqrt(N*np.pi)*RS); LC=L/2
SPIN=np.array([0]*NUP+[1]*(N-NUP)); SAME=jnp.asarray(SPIN[:,None]==SPIN[None,:])
OFF=jnp.asarray(~np.eye(N,dtype=bool)); IU=np.triu_indices(N,1)
def _shell(ns):
    m=np.array([(a,b) for a in range(-8,9) for b in range(-8,9)]); e=np.sum(m**2,1)
    o=np.lexsort((m[:,1],m[:,0],e)); m=m[o]; occ=m[:ns]
    half=[v for v in occ if v[0]>0 or (v[0]==0 and v[1]>0)]
    return jnp.asarray(np.array(half,float).reshape(-1,2)*(2*np.pi/L))
KH_UP=_shell(NUP); KH_DN=_shell(N-NUP)
def _gshells():
    m=np.array([(a,b) for a in range(-6,7) for b in range(-6,7)]); e=np.sum(m**2,1)
    shells=sorted(set(e[e>0].tolist()))[:4]
    return [jnp.asarray(m[e==s]*(2*np.pi/L)) for s in shells]
GSH=_gshells()
def _above(ns,nsh=6):
    m=np.array([(a,b) for a in range(-10,11) for b in range(-10,11)]); e=np.sum(m**2,1)
    o=np.lexsort((m[:,1],m[:,0],e)); m,e=m[o],e[o]; efs=int(e[ns-1])
    vals=sorted(set(int(v) for v in e if v>efs))[:nsh]; out=[]
    for sv in vals:
        ms=m[e==sv]; half=[v for v in ms if v[0]>0 or (v[0]==0 and v[1]>0)]
        out.append(jnp.asarray(np.array(half,float).reshape(-1,2)*(2*np.pi/L)))
    return out
BCS=_above(NUP) if AGP else []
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
    blind=[];spinr=[];gs=[];Zs={};Zt={}
    for iw,w_rs in enumerate((1.2,2.0,3.0)):
        w=w_rs*RS; g=jnp.exp(-r2/(2*w*w))*cut; gs.append(g); zw=z/w
        pw={0:jnp.ones_like(zw)}; p=jnp.ones_like(zw)
        for m in range(1,7): p=p*zw; pw[m]=p
        for m in (0,1,2,3,4,6):
            t=g*pw[m]; Zi=jnp.sum(t,1)
            blind.append(-(jnp.sum(jnp.abs(Zi)**2)-jnp.sum(jnp.abs(t)**2))/N)
            if m>=1:
                Zs[(iw,m)]=Zi; Zt[(iw,m)]=Zi/jnp.sqrt(_sat(m,w_rs)**2+jnp.abs(Zi)**2)
                tp=jnp.where(SAME,t,0.0); ta=jnp.where(~SAME,t,0.0)
                Zp=jnp.sum(tp,1); Za=jnp.sum(ta,1)
                spinr.append(-(jnp.sum(jnp.abs(Zp)**2)-jnp.sum(jnp.abs(tp)**2))/N)
                spinr.append(-(jnp.sum(jnp.abs(Za)**2)-jnp.sum(jnp.abs(ta)**2))/N)
                spinr.append(-2.0*jnp.sum(jnp.real(Zp*jnp.conj(Za)))/N)
    if C3KIND=='blind':
        c3=jnp.stack(blind)
    else:
        blind15=jnp.stack([blind[j*6+i] for j in range(3) for i in range(1,6)])
        c3=jnp.concatenate([blind15,jnp.stack(spinr)])
    out=[]; WS=(1.2,2.0,3.0)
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
    Ls=np.sqrt(np.pi*N); r=(x/RS).reshape(N,2)
    d=r[:,None,:]-r[None,:,:]; d=d-Ls*jnp.round(d/Ls); u=d/3.0; t=jnp.sum(u**2,-1)
    s=jnp.asarray(np.where(SPIN[:,None]==SPIN[None,:],1.0,-1.0))
    mask=OFF&(t<1.0); h0=jnp.where(mask,(1-t)**3,0.0); hs=[h0]
    for k in range(4): hs.append(hs[-1]*(t-0.42))
    pair=[]
    for k in range(5): pair.append(jnp.sum(hs[k][IU]))
    for k in range(5): pair.append(jnp.sum((s*hs[k])[IU]))
    W=jnp.stack([hs[0],hs[1],s*hs[0],s*hs[1]],-1)
    b=jnp.einsum('ijk,ijd->ikd',W,u); c=jnp.einsum('ijk,ijd,ije->ikde',W,u,u)
    out=list(pair)
    for l in (1,2):
        for k in range(4):
            for m in range(k+1):
                if l==1:
                    G=b[:,m][:,None,:]-W[:,:,m][...,None]*u; V=jnp.sum(u*G,axis=-1)
                else:
                    C=jnp.einsum('ide,ije->ijd',c[:,m],u); c0=jnp.trace(c[:,m],axis1=1,axis2=2)
                    G=2*(C-c0[:,None,None]*u/2-W[:,:,m][...,None]*u*t[...,None]*0.5)
                    V=jnp.sum(u*G,axis=-1)/2
                out.append(jnp.sum(W[:,:,k]*V))
    return jnp.stack(out)
def _gate(v,s=2.0):
    z=v/s; u=z/jnp.hypot(1.0,z)
    return s*(jnp.log(z+jnp.sqrt(z*z+1.0))+u**3/6.0+0.175*u**5)
def base_build(instance):
    p=instance['params']
    assert int(p['N_up'])==NUP and int(p['N_dn'])==N-NUP and float(p['rs'])==RS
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
            if AGP:
                dq=y[:NUP,None,:]-y[None,NUP:,:]
                G=1.0+2.0*jnp.sum(jnp.cos(jnp.einsum('ijd,kd->ijk',dq,KH_UP)),axis=-1)
                for s_idx,ks in enumerate(BCS):
                    G=G+params['agp_bcs'][s_idx]*(2.0*jnp.sum(jnp.cos(jnp.einsum('ijd,kd->ijk',dq,ks)),axis=-1))
                r2per=(L/np.pi)**2*jnp.sum(jnp.sin(np.pi/L*dq)**2,axis=-1)
                G=G+params['agp_g1'][0]*jnp.exp(-r2per/(2*RS**2))
                sgn,l=jnp.linalg.slogdet(G); sign=sign*sgn; la=la+l
            else:
                for ys,KH in ((y[:NUP],KH_UP),(y[NUP:],KH_DN)):
                    if ys.shape[0]==0: continue
                    ph=ys@KH.T; orb=jnp.concatenate([jnp.ones((ys.shape[0],1)),jnp.cos(ph),jnp.sin(ph)],1)
                    sgn,l=jnp.linalg.slogdet(orb); sign=sign*sgn; la=la+l
            c3f,extf=_feats(d,r2)
            la=la+params['c3']@c3f+params['cext']@extf
            la=la+_gate((_angular(xi)-params['ang_center'])@params['ang'])
            return sign,la
        return jax.vmap(one)(x)
    return apply_fn

# Frozen primary correction. The original parameter file is unchanged.
# Real Fourier moments on the nonnegative quadrant suffice for both y signs.
WEIGHTS = [
    [0.0, 0.00025474726770424695, -0.0006084938615950933, -0.0002737842890935803, -0.0003795053588487417, -0.00013149826050114474, 0.0001315401638937509, 0.0002011825001237872, 3.961179729732137e-05, -3.6155214124626804e-05, -1.686561558057864e-06, -4.863466524058448e-05, 1.106124937700184e-06],
    [0.00025474726770424695, -0.0032433739017758527, -0.0007133870997729178, 0.0002669958069837822, -0.0002799311012590189, -0.0003557655384918092, 0.0002408158765164817, 0.00039507167368980233, 6.05121098575565e-05, -6.470996466931634e-05, -1.1010919820868832e-05, -9.12228760581793e-05, 6.184267541893321e-07],
    [-0.0006084938615950933, -0.0007133870997729178, -0.0017772524576904817, 0.00041837182540652255, 4.603249170363031e-05, -0.00030235493285052644, 0.0003034334145116862, 0.00037361875295278973, 5.2251254001508786e-06, -4.218249667866544e-05, -3.370020065935494e-05, -7.323069603194633e-05, -4.130347558650977e-06],
    [-0.0002737842890935803, 0.0002669958069837822, 0.00041837182540652255, -0.0007734405450267171, 2.6494544014144192e-05, 2.7710210859020867e-05, 0.00037114495470898993, 0.00028811158818359533, -7.11616118108033e-05, -5.502680498203956e-06, -7.080028547038657e-05, -4.371698711476157e-05, -1.1939252423037522e-05],
    [-0.0003795053588487417, -0.0002799311012590189, 4.603249170363031e-05, 2.6494544014144192e-05, -4.779865097963488e-05, 0.0003237805561726194, 0.0003807006236376565, 6.05121098575565e-05, -7.217002940777413e-05, -3.4706571569004156e-06, -8.930997906241863e-05, -1.7179188629276962e-05, -1.1892885890289473e-05],
    [-0.00013149826050114474, -0.0003557655384918092, -0.00030235493285052644, 2.7710210859020867e-05, 0.0003237805561726194, 0.00039507167368980233, 0.00018238286087097336, -7.130854442743167e-05, -1.2755502514622715e-05, -4.8644998752176384e-05, -7.323069603194633e-05, -9.69909835831678e-07, 0.0],
    [0.0001315401638937509, 0.0002408158765164817, 0.0003034334145116862, 0.00037114495470898993, 0.0003807006236376565, 0.00018238286087097336, -6.662708705406758e-05, -4.218249667866544e-05, -3.373123116115728e-06, -9.091536968476576e-05, -1.9989476804927044e-05, -1.593118554117748e-05, 0.0],
    [0.0002011825001237872, 0.00039507167368980233, 0.00037361875295278973, 0.00028811158818359533, 6.05121098575565e-05, -7.130854442743167e-05, -4.218249667866544e-05, -3.437980350349951e-06, -8.445183361159336e-05, -4.371698711476157e-05, -5.702558393636215e-06, 0.0, 0.0],
    [3.961179729732137e-05, 6.05121098575565e-05, 5.2251254001508786e-06, -7.11616118108033e-05, -7.217002940777413e-05, -1.2755502514622715e-05, -3.373123116115728e-06, -8.445183361159336e-05, -5.5453157501949667e-05, 6.184267541893321e-07, -6.566926919399214e-06, 0.0, 0.0],
    [-3.6155214124626804e-05, -6.470996466931634e-05, -4.218249667866544e-05, -5.502680498203956e-06, -3.4706571569004156e-06, -4.8644998752176384e-05, -9.091536968476576e-05, -4.371698711476157e-05, 6.184267541893321e-07, -9.221687097457678e-06, 0.0, 0.0, 0.0],
    [-1.686561558057864e-06, -1.1010919820868832e-05, -3.370020065935494e-05, -7.080028547038657e-05, -8.930997906241863e-05, -7.323069603194633e-05, -1.9989476804927044e-05, -5.702558393636215e-06, -6.566926919399214e-06, 0.0, 0.0, 0.0, 0.0],
    [-4.863466524058448e-05, -9.12228760581793e-05, -7.323069603194633e-05, -4.371698711476157e-05, -1.7179188629276962e-05, -9.69909835831678e-07, -1.593118554117748e-05, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
    [1.106124937700184e-06, 6.184267541893321e-07, -4.130347558650977e-06, -1.1939252423037522e-05, -1.1892885890289473e-05, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
]
TRIPLES = [
    [[-5, 0], [2, -4], [3, 4]],
    [[-5, 0], [2, 4], [3, -4]],
    [[-4, -3], [0, 5], [4, -2]],
    [[-4, -2], [0, 5], [4, -3]],
    [[-5, -1], [1, 4], [4, -3]],
    [[-5, 1], [1, -4], [4, 3]],
    [[-4, -1], [1, 5], [3, -4]],
    [[-4, 1], [1, -5], [3, 4]]
]
SCALES = [8.990764790376972e-05, 8.990764790376972e-05, 8.990764790376972e-05, 8.990764790376972e-05, 4.626628856374133e-05, 4.626628856374133e-05, 4.626628856374133e-05, 4.626628856374133e-05]


def correction(x):
    phase = x.reshape(-1,21,2)*(2*np.pi/(30*np.sqrt(21*np.pi)))
    arg = phase[...,None]*jnp.arange(13)
    basis = jnp.concatenate((jnp.cos(arg),jnp.sin(arg)),axis=-1)
    moments = basis[:,:,0,:].swapaxes(1,2) @ basis[:,:,1,:]
    blocks = moments.reshape(-1,2,13,2,13)
    # Averaging |rho(i,j)|² and |rho(i,-j)|² cancels all cross terms.
    power = (blocks*blocks).sum(axis=(1,3))
    u = -0.026208615178037794 + (power*jnp.asarray(WEIGHTS)).sum(axis=(1,2))
    h = np.array(TRIPLES)
    i,j = np.abs(h[...,0]),np.abs(h[...,1])
    sx,sy = np.sign(h[...,0]),np.sign(h[...,1])
    re = moments[:,i,j] - sx*sy*moments[:,i+13,j+13]
    im = sx*moments[:,i+13,j] + sy*moments[:,i,j+13]
    rr = re[:,:,0]*re[:,:,1] - im[:,:,0]*im[:,:,1]
    ri = re[:,:,0]*im[:,:,1] + im[:,:,0]*re[:,:,1]
    return jnp.tanh(u + (rr*re[:,:,2]-ri*im[:,:,2]) @ jnp.asarray(SCALES))


def build(instance):
    if instance["instance_id"] != "HEG2D/square_21_P_21_0_30":
        raise ValueError("expected the polarized 21-electron square at rs=30")
    parent = base_build(instance)
    def apply(params,x):
        sign, logabs = parent(params,x)
        return sign, logabs + correction(x)
    return apply
