"""Direct paired MCMC for star14_30 vs PR 52 (3D 14e rs30). Coordinates in bohr."""
import importlib.util, ctypes as ct, numpy as np, jax, os
jax.config.update('jax_enable_x64', True)
import jax.numpy as jnp
HERE = os.path.dirname(os.path.abspath(__file__))
R = os.path.join(HERE, '..', 'heg-periodic-fields') + '/'
N, RS = 14, 30.
L = RS * (N * 4 * np.pi / 3) ** (1 / 3.)   # bohr
INST = dict(model='HEG3D', lattice='sc', params=dict(N_up=7, N_dn=7, rs=30))

def module(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    o = importlib.util.module_from_spec(spec); spec.loader.exec_module(o); return o

_gas = ct.CDLL('/workspace/hubbard/heg/physics5/codex_winding_98e6197/native_work/gas.so')
_gas.sample.restype = None
_gas.sample.argtypes = [ct.c_int]*3 + [ct.c_double, ct.c_void_p] + [ct.c_int]*5 + [ct.c_double, ct.c_void_p, ct.c_void_p, ct.c_void_p, ct.c_void_p]
_gp = np.zeros(80); _gp[:36] = np.load(R + 'modes/cycle-14_30.npz')['base']

def potential_hartree(x):
    """Ewald Coulomb energy (Hartree, total) from the compiled base sampler; input bohr -> rs units."""
    x = np.ascontiguousarray(np.asarray(x, float).reshape(-1, 42) / RS)
    out = np.empty((len(x), 48))
    _gas.sample(3, 14, 7, 30., _gp.ctypes.data, 0, len(x), 0, 0, 0, 0., (x).ctypes.data, out.ctypes.data, None, None)
    return out[:, 4] / RS

class State:
    def __init__(self, which):
        if which == 'star':
            mod = module(R + 'shells/state3.py', 'st3'); p = dict(np.load(R + 'shells/star14_30.npz'))
        elif which == 'pr52':
            mod = module(R + 'modes/state.py', 'modes'); p = dict(np.load(R + 'modes/cycle-14_30.npz'))
        else:
            raise ValueError(which)
        self.which = which
        fj = mod.make(INST, jnp)
        fn = lambda z: fj(p, z)[1]
        self.logp = jax.jit(jax.vmap(fn))
        self.vg = jax.jit(jax.vmap(jax.value_and_grad(fn)))
        self.fn = mod.make(INST, np); self.p = p

    def logpsi(self, x):
        return np.asarray(self.logp(jnp.asarray(np.asarray(x).reshape(-1, 42))))

    def local(self, x, h=1e-4):
        """returns dict of arrays: logpsi, E_loc (uHa/e), kinetic_grad estimator (uHa/e), V (Ha)"""
        x = np.asarray(x, float).reshape(-1, 42)
        vals, grads = self.vg(jnp.asarray(x)); vals = np.asarray(vals); grads = np.asarray(grads)
        E = np.eye(42) * h
        B = len(x)
        xs = np.concatenate([(x[:, None, :] + E[None]).reshape(-1, 42), (x[:, None, :] - E[None]).reshape(-1, 42)])
        parts = [np.asarray(self.logp(jnp.asarray(xs[i:i+672]))) for i in range(0, len(xs), 672)]
        v = np.concatenate(parts).reshape(2, B, 42)
        lap = (v[0] + v[1] - 2 * vals[:, None]).sum(1) / h**2
        g2 = (grads**2).sum(1)
        V = potential_hartree(x)
        eloc = 1e6 / N * (V - 0.5 * (lap + g2))
        kgrad = 1e6 / N * (V + 0.5 * g2)
        return dict(logpsi=vals, eloc=eloc, kgrad=kgrad, V=V, lap=lap, g2=g2)
