import sys, json, numpy as np, jax, jax.numpy as jnp
jax.config.update("jax_enable_x64", True)
sys.path.insert(0, "/workspace/x_dense_3d_14_38/verifier1143")
from qrec_verify import continuum as CT
sys.path.insert(0, "."); import pol7c as p
for rs in (1., 2., 5., 10.):
    inst = json.load(open(f"/workspace/hubbard/qmbl/data/HEG3D/sc_7_P_7_0_{int(rs)}.json"))
    cell = CT.cell_from_instance(inst); ew = CT.Ewald.build(cell.A)
    C = p.Cell(rs)
    print(rs, 'L verifier', cell.A[0,0]/rs, 'L pol', C.L, 'kappa', ew.kappa, 'nimg', ew.images.shape, 'nG', ew.G.shape)
    rng = np.random.default_rng(3); X = rng.uniform(size=(512, 7, 3)) @ cell.A; X[:100] = X[:100]*0.2 + X[:1]*0.8
    Vv = np.asarray(jax.jit(jax.vmap(ew.energy_fn(7)))(X.reshape(512, -1)))
    Vp = np.asarray(jax.jit(jax.vmap(lambda z: p.potential(C, z.reshape(7,3))))(X.reshape(512,-1)/rs)) * 7 / 1e6
    print('  fitted potential diff uHa/e max', np.abs(Vp-Vv).max()/7*1e6)
