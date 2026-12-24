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
x,i,j,T=cases[228]
mid=x[i]+T/2; u=T/np.linalg.norm(T)
print('RC',C.RC,'|T|/2',np.linalg.norm(T)/2)
for e in [1e-3,1e-4,1e-5,1e-6,1e-7,-1e-7,-1e-6,-1e-5,-1e-4,-1e-3]:
    xx=x.copy(); xx[j]=mid+e*np.linalg.norm(T)*u
    y=np.asarray(b.backflow(C,P,jnp.asarray(xx)))
    lp=complex(b.logpsi(C,P,jnp.asarray(xx)))
    dij=np.asarray(b.minimg(C, jnp.asarray(xx[j]-xx[i])))
    print('%+.0e'%e,'log|psi| %.6f'%lp.real,'phase %.4f'%lp.imag,'y_j',np.round(y[j],5),'minimg xj-xi',np.round(dij,4), 'raw xj-xi', np.round(xx[j]-xx[i],4))
# backflow displacement of j from other electrons: which pair distances
