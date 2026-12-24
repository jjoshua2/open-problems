import os, sys, time; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, ctypes, json, jax; jax.config.update('jax_enable_x64', True)
npz, fst, inst = sys.argv[1:4]; inst = json.load(open(inst)); per = inst['boundary'] == 'P'; S = __import__('state_p' if per else 'state'); N = inst['n_sites']
so = ctypes.CDLL(os.path.dirname(os.path.abspath(__file__)) + '/fstate.so'); assert so.qmbl_init(fst.encode()) == 0; z = np.load(npz); rng = np.random.default_rng(0)
X = np.concatenate([z['x'][:128], rng.choice([-1, 1], (128, N))]).astype(np.int8); re = np.empty(256); im = np.empty(256); P = lambda a: a.ctypes.data_as(ctypes.c_void_p)
so.logpsi(P(X), 256, N, P(re), P(im)); r = np.asarray(S.build(inst)(S.load_params(npz), jax.numpy.asarray(X, float))); d = re - r
print('trained configs: max |diff|', abs(d[:128]).max(), 'spread', d[:128].std(), '| random:', abs(d[128:]).max(), ' log psi', r[:2])
Y = np.tile(X, (16, 1)); re = np.empty(4096); im = np.empty(4096); t = time.time(); [so.logpsi(P(Y), 4096, N, P(re), P(im)) for _ in range(5)]; print('us per configuration, thread', (time.time() - t) / 5 / 4096 * 1e6 * int(os.environ.get('OMP_NUM_THREADS', 4)))
