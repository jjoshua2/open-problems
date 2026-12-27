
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

# Frozen refitted correction. The original parameter file is unchanged.
# Real Fourier moments on the nonnegative quadrant suffice for both y signs.
WEIGHTS = [
    [0.0, -0.006253698332900792, 0.00034831289561203265, 4.503101283493503e-05, -0.00022858811570621352, -0.00017329214998927205, 0.00015955587253080645, 2.555385850574227e-05, 4.513247018086112e-05, 1.5163492718837773e-05, 5.508469981424485e-06, -2.609240533900931e-05, -3.903844497755549e-06],
    [-0.006253698332900792, 0.003622688434388557, -0.0002208118424581004, 0.00030059989067745207, 9.916661824349066e-06, -0.00042357371392089013, 0.0002854737594096699, 5.497979264718483e-05, 8.966009789028266e-05, 2.8629564912969217e-05, 7.368285077817776e-06, -5.070521631362315e-05, -7.2627437267589444e-06],
    [0.00034831289561203265, -0.0002208118424581004, -0.00040060737296377833, 0.0001042665500785467, -5.8833759506419946e-05, -0.0002592668678018888, 0.0002464146458381922, 6.636929112122155e-05, 8.787296465165839e-05, 2.359847883054483e-05, -3.4706202464976215e-06, -4.630244961636914e-05, -5.639086710045712e-06],
    [4.503101283493503e-05, 0.00030059989067745207, 0.0001042665500785467, -0.0004473647072102215, -0.00021214103120315814, 0.00015595926367358644, 0.00014854756492005934, 8.110873360987743e-05, 8.055988587426607e-05, 1.5406732080843982e-05, -2.119371643686918e-05, -3.908031341366487e-05, -2.9691381421332825e-06],
    [-0.00022858811570621352, 9.916661824349066e-06, -5.8833759506419946e-05, -0.00021214103120315814, 9.066856362793068e-05, 0.0002337226534278518, 6.260947881652892e-05, 8.966009789028266e-05, 3.6466034975446265e-05, 1.2221922594239475e-05, -3.995522444851949e-05, -2.4384669998453503e-05, -8.821445415962361e-07],
    [-0.00017329214998927205, -0.00042357371392089013, -0.0002592668678018888, 0.00015595926367358644, 0.0002337226534278518, 5.497979264718483e-05, 8.574315069748061e-05, 7.413514188998211e-05, 1.702651340381597e-05, -1.0609905654977276e-05, -4.630244961636914e-05, -6.719674362035334e-06, 0.0],
    [0.00015955587253080645, 0.0002854737594096699, 0.0002464146458381922, 0.00014854756492005934, 6.260947881652892e-05, 8.574315069748061e-05, 8.555036597123013e-05, 2.359847883054483e-05, 1.101693996284897e-05, -4.2421915767333756e-05, -2.6787075250096298e-05, -1.181681931193954e-06, 0.0],
    [2.555385850574227e-05, 5.497979264718483e-05, 6.636929112122155e-05, 8.110873360987743e-05, 8.966009789028266e-05, 7.413514188998211e-05, 2.359847883054483e-05, 1.181821754904874e-05, -3.249065785502127e-05, -3.908031341366487e-05, -5.101530914421992e-06, 0.0, 0.0],
    [4.513247018086112e-05, 8.966009789028266e-05, 8.787296465165839e-05, 8.055988587426607e-05, 3.6466034975446265e-05, 1.702651340381597e-05, 1.101693996284897e-05, -3.249065785502127e-05, -4.195220665054179e-05, -7.2627437267589444e-06, -4.870961338104961e-07, 0.0, 0.0],
    [1.5163492718837773e-05, 2.8629564912969217e-05, 2.359847883054483e-05, 1.5406732080843982e-05, 1.2221922594239475e-05, -1.0609905654977276e-05, -4.2421915767333756e-05, -3.908031341366487e-05, -7.2627437267589444e-06, -6.840106776752e-07, 0.0, 0.0, 0.0],
    [5.508469981424485e-06, 7.368285077817776e-06, -3.4706202464976215e-06, -2.119371643686918e-05, -3.995522444851949e-05, -4.630244961636914e-05, -2.6787075250096298e-05, -5.101530914421992e-06, -4.870961338104961e-07, 0.0, 0.0, 0.0, 0.0],
    [-2.609240533900931e-05, -5.070521631362315e-05, -4.630244961636914e-05, -3.908031341366487e-05, -2.4384669998453503e-05, -6.719674362035334e-06, -1.181681931193954e-06, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
    [-3.903844497755549e-06, -7.2627437267589444e-06, -5.639086710045712e-06, -2.9691381421332825e-06, -8.821445415962361e-07, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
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
SCALES = [4.6190670810351057e-05, 4.6190670810351057e-05, 4.6190670810351057e-05, 4.6190670810351057e-05, 2.0031440354523287e-05, 2.0031440354523287e-05, 2.0031440354523287e-05, 2.0031440354523287e-05]


def correction(x):
    phase = x.reshape(-1,21,2)*(2*np.pi/(30*np.sqrt(21*np.pi)))
    arg = phase[...,None]*jnp.arange(13)
    basis = jnp.concatenate((jnp.cos(arg),jnp.sin(arg)),axis=-1)
    moments = basis[:,:,0,:].swapaxes(1,2) @ basis[:,:,1,:]
    blocks = moments.reshape(-1,2,13,2,13)
    # Averaging |rho(i,j)|² and |rho(i,-j)|² cancels all cross terms.
    power = (blocks*blocks).sum(axis=(1,3))
    u = -0.012305386721330648 + (power*jnp.asarray(WEIGHTS)).sum(axis=(1,2))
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
