import sys, numpy as np, jax, jax.numpy as jnp, itertools
import bcc27 as b
rs=30.; pf=sys.argv[1]
C=b.Cell(rs); z=np.load(pf); P0=b.init(C); P={k: jnp.asarray(z[k] if k in z.files else P0[k], float) for k in P0}
L=jax.jit(jax.vmap(lambda x: b.logpsi(C,P,x)))
rng=np.random.default_rng(3)
latt=[np.array(t,float)@C.A for t in itertools.product((-1,0,1),repeat=3)]; latt=[T for T in latt if np.linalg.norm(T)>1e-9]
worst=[]
for trial in range(150):
    x0=rng.random((27,3))@C.A
    i,j=rng.choice(27,2,replace=False)
    f=(x0[j]-x0[i])@C.Ainv; k=rng.integers(3)
    tgt=x0[j]+(np.round(f[k])+0.5*rng.choice([-1,1])-f[k])*C.A[k]
    cases=[("pp",tgt,C.A[k]/np.linalg.norm(C.A[k]))]+[("ws",x0[i]+T/2,T/np.linalg.norm(T)) for T in latt]
    A_=[];B_=[]
    for name,mid,u in cases:
        xa=x0.copy(); xa[j]=mid-1e-8*u; xb=x0.copy(); xb[j]=mid+1e-8*u; A_.append(xa); B_.append(xb)
    va=np.asarray(L(jnp.asarray(A_))); vb=np.asarray(L(jnp.asarray(B_)))
    for n,(name,_,_) in enumerate(cases):
        dl=abs(vb[n].real-va[n].real); dph=abs((vb[n].imag-va[n].imag+np.pi)%(2*np.pi)-np.pi)
        if dph<1.0: worst.append((dl,trial,n,name,va[n].real,vb[n].real, dph))
    if trial==0: saved=(x0,)
worst.sort(key=lambda t:-t[0])
for w in worst[:8]: print("%.3e"%w[0], w[1:4], "logpsi %.4f %.4f"%(w[4],w[5]), "dphase %.2e"%w[6])
# scan the worst case across the plane with larger offsets
dl,trial,n,name,*_=worst[0]
rng=np.random.default_rng(3)
for t in range(trial+1):
    x0=rng.random((27,3))@C.A
    i,j=rng.choice(27,2,replace=False)
    f=(x0[j]-x0[i])@C.Ainv; k=rng.integers(3)
    tgt=x0[j]+(np.round(f[k])+0.5*rng.choice([-1,1])-f[k])*C.A[k]
    cases=[("pp",tgt,C.A[k]/np.linalg.norm(C.A[k]))]+[("ws",x0[i]+T/2,T/np.linalg.norm(T)) for T in latt]
mid,u=cases[n][1],cases[n][2]
print("scan", name, "i j", i, j)
for e in [-1e-2,-1e-3,-1e-4,-1e-5,-1e-6,-1e-7,0,1e-7,1e-6,1e-5,1e-4,1e-3,1e-2]:
    xx=x0.copy(); xx[j]=mid+e*u
    v=complex(L(jnp.asarray(xx[None]))[0])
    # min distances of j to other electrons
    dd=np.asarray(b.disp(C,jnp.asarray(xx))); R=np.sqrt((dd[j]**2).sum(-1)); R[j]=np.inf
    print("%+.0e"%e, "log|psi| %.6f phase %.6f"%(v.real, v.imag), "min pair dist %.4f"%R.min(), "npair<rc", int((R<C.RCUT).sum()))
