import numpy as np, jax, jax.numpy as jnp, time, jstate as js, fn
r = np.random.default_rng(3); C = js.Cell(26, 30); print("potential fit error", C.verr); P = {k: jnp.asarray(r.normal(size=np.shape(v)) * dict(u=.3, h=.1, p=.05, ps=.02, fg=.3, fv=.3, ft=.3, fs=.01, f0=.5, orb=.05, flow=.01)[k]) for k, v in js.init().items()}
x = jnp.asarray(np.load("/home/user/banks/bankA.npz")["x"][::12, 5].reshape(-1, 26, 2), float); f = lambda y: js.local(C, P, y.reshape(26, 2))["val"]
o = jax.vmap(lambda y: js.local(C, P, y))(x); g = jax.vmap(jax.grad(f))(x.reshape(-1, 52)); h = jax.vmap(lambda y: jnp.trace(jax.hessian(f)(y)))(x.reshape(-1, 52))
print("gradient vs autodiff", np.abs(np.asarray(g).reshape(-1, 26, 2) - o["grad"]).max(), "Laplacian", np.abs(h - o["lap"]).max(), "of", np.abs(h).max())
s = fn.load("nodes/params-26_30.npz"); print("potential vs engine", np.abs(np.asarray(o["V"]) - s.ev(np.asarray(x))[0][:, 5]).max(), "uHa/e")
P2 = {k: jnp.zeros_like(v) for k, v in P.items()}; p = np.load(fn.PARENT + "/nodes/params-26_30.npz")["field"]; F = p[:32].reshape(4, 8); P2.update(fg=F[:, :2], fv=F[:, 2:5], ft=F[:, 5:], fs=p[32:40], f0=p[40]); s3 = s.copy(b=np.zeros(36)); s3.b[:] = 0
a = jax.vmap(lambda y: js.local(C, P2, y))(x); P3 = {**P2, "fg": 0 * F[:, :2], "fv": 0 * F[:, 2:5], "ft": 0 * F[:, 5:], "fs": 0 * p[32:40], "f0": 0.}; b = jax.vmap(lambda y: js.local(C, P3, y))(x); e = s3.val(np.asarray(x))[:, 0] - s3.copy(f=0 * p).val(np.asarray(x))[:, 0]; print("three-electron field vs engine", np.abs(np.asarray(a["val"] - b["val"]) - e).max())
X = jnp.asarray(np.load("/home/user/banks/bankA.npz")["x"][:, ::30].reshape(-1, 26, 2)[:2048], float); L = jax.jit(jax.vmap(lambda y: js.local(C, P, y)["E"])); D = dict(T=2e-3, w=700., m=-31944., c=200.); A = jax.jit(jax.vmap(jax.grad(lambda y: js.action(C, P, D, y))))
for nm, q in (("E_L", L), ("gradient of the action", A)): q(X); t = time.time(); np.asarray(q(X)); print(nm, "us per sample", (time.time() - t) / len(X) * 1e6)
