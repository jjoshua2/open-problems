import numpy as np, jax, jax.numpy as jnp
import bcc27 as b
rs=30.; C=b.Cell(rs)
z=np.load('packaged/bcc27_rs30_it14.npz'); P={k:jnp.asarray(z[k],float) for k in z.files if k!='rs'}
lpv=jax.jit(jax.vmap(lambda x: b.logpsi(C,P,x)))
rng=np.random.default_rng(7)
latt=[i*C.A[0]+j*C.A[1]+k*C.A[2] for i in (-1,0,1) for j in (-1,0,1) for k in (-1,0,1)]
latt=[T for T in latt if np.linalg.norm(T)>1e-9]
worst=[]
for trial in range(300):
    x=rng.random((27,3))@C.A
    i,j=rng.choice(27,2,replace=False)
    T=latt[rng.integers(len(latt))]
    # move electron j through the point where min image of x_j - x_i switches: midpoint x_i + T/2, along T
    mid=x[i]+T/2; u=T/np.linalg.norm(T)
    eps=1e-7*np.linalg.norm(T)
    xa=x.copy(); xa[j]=mid-eps*u; xb=x.copy(); xb[j]=mid+eps*u
    # wrap xb into cell
    v=np.asarray(lpv(jnp.asarray([xa,xb])))
    dl=(v[1].real-v[0].real)
    # distance of separation to other electrons? record
    worst.append((abs(dl), trial, i, j))
worst.sort(reverse=True)
print('largest |dlog| across min-image switch planes:', [(round(w[0],6)) for w in worst[:10]])
print('median', np.median([w[0] for w in worst]))
