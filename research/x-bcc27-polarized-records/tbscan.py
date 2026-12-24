import sys, numpy as np, jax, jax.numpy as jnp
import bcc27 as b
rs=float(sys.argv[1]); crystal=sys.argv[2]=='1'
C=b.Cell(rs); P0=b.init(C,crystal)
src=sys.argv[3]
z=np.load(src); P={k: jnp.asarray(z[k] if k in z.files else P0[k], float) for k in P0}
loc=jax.jit(jax.vmap(lambda P,x: b.make_local(C)(P,x)[0].real,(None,0)))
LP=jax.jit(jax.vmap(lambda P,x: b.logpsi(C,P,x.reshape(27,3)).real,(None,0)))
key=jax.random.key(3); n=64
x=(jax.random.uniform(key,(n,27,3))@jnp.asarray(C.A)).reshape(n,81)
# burn with base
P=dict(P); l=LP(P,x); step=0.12*C.L
@jax.jit
def sweep(P,x,l,key,step):
    for j in range(27):
        key,k1,k2=jax.random.split(key,3)
        prop=x.reshape(-1,27,3).at[:,j].add(step*jax.random.normal(k1,(n,3)))
        f=prop@jnp.asarray(C.Ainv); prop=((f-jnp.floor(f))@jnp.asarray(C.A)).reshape(-1,81)
        l2=LP(P,prop); u=jnp.log(jax.random.uniform(k2,(n,)))<2*(l2-l)
        x=jnp.where(u[:,None],prop,x); l=jnp.where(u,l2,l)
    return x,l,key
for i in range(40): x,l,key=sweep(P,x,l,key,step)
rng=np.random.default_rng(28)
for amp in [0.0,0.001,0.002,0.005,0.01,0.02]:
    Q=dict(P)
    for k in ('fs','f0','fv','ft'):
        Q[k]=jnp.asarray(amp*rng.choice([-1.0,1.0],size=np.shape(P0[k])))
    xs=[]; xx=x; ll=LP(Q,xx)
    for i in range(30): xx,ll,key=sweep(Q,xx,ll,key,step)
    Es=[]
    for i in range(12):
        for _ in range(2): xx,ll,key=sweep(Q,xx,ll,key,step)
        Es.append(np.asarray(loc(Q,xx)))
    E=np.concatenate(Es); print(rs, crystal, 'tb amp', amp, 'E %.1f +- %.1f sd %.0f'%(E.mean(), E.std()/np.sqrt(len(E))*2, E.std()), flush=True)
