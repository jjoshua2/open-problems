"""Why did a random 0.15-box draw give ~-3.2e6 uHa/e? Inspect pair distances, kinetic vs potential."""
import sys; sys.path.insert(0,'.')
import numpy as np, crys64 as c, jax, jax.numpy as jnp
C = c.Cell(125.0); A = C.A; Ai = C.Ainv
z = np.load("ckpt/sr_dula.npz"); P = c.unflatten(jnp.asarray(z["th"])); print("ckpt rounds", int(z["rounds"]))
f = lambda P, q: c.logpsi_one(C, P, q)[0]
loc = c.make_local(C)
def parts(x):
    E = float(loc(P, jnp.asarray(x))[0]); V = float(C.vfun(jnp.asarray(x))); return E*1e6/64, V*1e6/64, (E-V)*1e6/64
def rmin(x):
    x = x.reshape(64,3); D = x[:,None]-x[None]; fr = D@Ai; D = D-np.round(fr)@A; d = np.sqrt((D**2).sum(-1)); d[np.eye(64,dtype=bool)] = 1e9
    return d.min(), np.sort(d,1)[:,0][:5]
rng = np.random.default_rng(1)
_ = rng.normal(size=(3,64,3))
fr0 = rng.uniform(size=(1,3)) + 0.15*(rng.uniform(size=(64,3))-0.5); Xc = (fr0 @ A).reshape(192)
print("reproduced draw: E,V,T", np.round(parts(Xc),1), "rmin", rmin(Xc)[0])
print("== random 0.15 draws")
for k in range(8):
    fr0 = rng.uniform(size=(1,3)) + 0.15*(rng.uniform(size=(64,3))-0.5); X = (fr0 @ A).reshape(192)
    print(k, np.round(parts(X),1), "rmin %.2f" % rmin(X)[0])
print("== random 0.3 draws")
for k in range(4):
    fr0 = rng.uniform(size=(1,3)) + 0.3*(rng.uniform(size=(64,3))-0.5); X = (fr0 @ A).reshape(192)
    print(k, np.round(parts(X),1), "rmin %.2f" % rmin(X)[0])
print("== uniform draws")
for k in range(4):
    X = (rng.uniform(size=(64,3)) @ A).reshape(192)
    print(k, np.round(parts(X),1), "rmin %.2f" % rmin(X)[0])
print("== two electrons approaching: sites, move electron 1 toward electron 0")
S = C.sites.copy()
d0 = S[1]-S[0]; d0 = d0 - np.round(d0@Ai)@A
for frac in [1.0, 0.5, 0.2, 0.1, 0.05, 0.02, 0.01]:
    X = S.copy(); X[1] = S[0] + frac*d0
    print("frac", frac, "sep %.2f" % (frac*np.linalg.norm(d0)), np.round(parts(X.reshape(192)),2), "lp %.2f" % float(f(P, jnp.asarray(X.reshape(192)))))
