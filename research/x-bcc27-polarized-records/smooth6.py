import numpy as np, jax, jax.numpy as jnp
import bcc27 as b
rs=30.; C=b.Cell(rs)
z=np.load('packaged/bcc27_rs30_it14.npz'); P={k:jnp.asarray(z[k],float) for k in z.files if k!='rs'}
rng=np.random.default_rng(7)
latt=[i*C.A[0]+j*C.A[1]+k*C.A[2] for i in (-1,0,1) for j in (-1,0,1) for k in (-1,0,1)]
latt=[T for T in latt if np.linalg.norm(T)>1e-9]
cases=[]
for trial in range(300):
    x=rng.random((27,3))@C.A
    i,j=rng.choice(27,2,replace=False)
    T=latt[rng.integers(len(latt))]
    cases.append((x,i,j,T))
def comps(x):
    x=jnp.asarray(x)
    y=b.backflow(C,P,x); U=b.logU(C,P,x); s,l=b.fluid_det(C,y)
    return float(U), float(l), float(jnp.log(jnp.abs(s))), np.asarray(y)
res=[]
for n,(x,i,j,T) in enumerate(cases):
    mid=x[i]+T/2; u=T/np.linalg.norm(T); eps=1e-7*np.linalg.norm(T)
    xa=x.copy(); xa[j]=mid-eps*u; xb=x.copy(); xb[j]=mid+eps*u
    a=comps(xa); c=comps(xb)
    res.append((abs(a[0]+a[1]+a[2]-c[0]-c[1]-c[2]), n, a[0]-c[0], a[1]-c[1], a[2]-c[2], np.abs(a[3]-c[3]).max()))
res.sort(reverse=True)
for r in res[:6]: print('trial',r[1],'|dl| %.5f'%r[0],'dU %.5f'%r[2],'dlogdet %.5f'%(r[3]+r[4]),'max backflow shift %.5f'%r[5], 'T', np.round(cases[r[1]][3],3), 'pair',cases[r[1]][1:3])
