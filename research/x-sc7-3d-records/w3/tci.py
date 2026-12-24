import os, sys, time, numpy as np
sys.path.insert(0, '.'); import pol7b as p, jax, jax.numpy as jnp
rs=10.; C=p.Cell(rs)
z0=np.load('/workspace/x_sc7_3d/st6_rs10.npz'); Dd, cc = z0['D'], z0['c']
for K in (16, 64):
    o=np.argsort(-np.abs(cc))[:K]; D, c = Dd[o], cc[o]; c=c/np.linalg.norm(c)
    ci=p.make_ci(z0['K'], D); P=p.init(c); P={k:jnp.asarray(v,float) for k,v in P.items()}
    loc=jax.jit(jax.vmap(p.make_local(C, ci), (None,0)))
    x=np.random.default_rng(0).random((256,21))*C.L
    t=time.time(); E=loc(P,x)[0].block_until_ready(); tc=time.time()-t
    t=time.time(); E=loc(P,x)[0].block_until_ready(); print(K, 'compile', tc, 'eval', time.time()-t, float(E.real.mean()), float(jnp.abs(E.imag).max()), flush=True)
