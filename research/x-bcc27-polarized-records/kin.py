import sys, numpy as np, jax, jax.numpy as jnp
import bcc27 as b
rs=float(sys.argv[1]); C=b.Cell(rs)
z=np.load(sys.argv[2]); P={k:jnp.asarray(z[k],float) for k in z.files if k!='rs'}
if 'la' in sys.argv[3:]: pass
f=lambda x: b.logpsi(C,P,x.reshape(b.N,3))
loc=jax.jit(b.make_local(C))
def fd_T(x, h):
    # finite differences of psi (not log psi): T = -1/2 lap psi / psi
    x=np.asarray(x); l0=complex(f(jnp.asarray(x)))
    lap=0j
    for j in range(len(x)):
        e=np.zeros(len(x)); e[j]=h
        lp=complex(f(jnp.asarray(x+e))); lm=complex(f(jnp.asarray(x-e)))
        lap += np.exp(lp-l0)+np.exp(lm-l0)-2
    lap/=h*h
    return -0.5*C.K*lap
rng=np.random.default_rng(11)
n=int(sys.argv[3]) if len(sys.argv)>3 else 12
out=[]
for s in range(n):
    x=(rng.random((b.N,3))@C.A).reshape(-1)
    E,lp=loc(P,jnp.asarray(x)); E=complex(E)
    V=1e6/b.N*float(C.vfun(jnp.asarray(x*rs)))
    Trr=(E-V).real
    T1=fd_T(x,1e-3).real; T2=fd_T(x,3e-4).real
    out.append((Trr,T1,T2,E.real))
    print(s,'T_revrev %.1f  T_fd(1e-3) %.1f  T_fd(3e-4) %.1f   E_revrev %.1f  E_fd %.1f'%(Trr,T1,T2,E.real,E.real-Trr+T2))
o=np.array(out); print('mean E revrev %.1f  mean E fd %.1f'%(o[:,3].mean(), (o[:,3]-o[:,0]+o[:,2]).mean()))
