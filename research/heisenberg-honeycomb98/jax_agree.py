import sys, json, numpy as np, jax
jax.config.update('jax_enable_x64', True)
import jax.numpy as jnp
sys.path.insert(0, '/workspace/x_dense_3d_14_38/verifier1143')
sys.path.insert(0, 'repo/research/lattice-energy-factor')
sys.path.insert(0, 'repo/research/lattice-energy-factor/entry')
import pair, state
from qrec_verify import hamiltonians as HH
inst = json.load(open('/workspace/x_dense_3d_14_38/verifier1143/instances/Heisenberg/honeycomb-7x7_98_P.json'))
H = HH.build(inst).hamiltonian
g = np.load('geom.npz'); nn = g['nn'].astype(np.int32); sub = g['sub']; N = 98
hop = np.zeros((N, N))
for i, j in nn: hop[i, j] = hop[j, i] = -1.0
e, v = np.linalg.eigh(hop)
f0 = v[:, :N//2] @ v[:, :N//2].T
sgnB = np.where(sub == 1, -1.0, 1.0)  # B = basis 1 = odd index
# entry multiplies det by (-1)^{sum up indices}. odd indices are B.
fn = state.build({'n_sites': N})
rng = np.random.default_rng(5)
X = np.array([rng.permutation(np.repeat([1, -1], 49)) for _ in range(10)], np.int32)
xp, mels = H.get_conn_padded(X.astype(np.int8)); xp=np.asarray(xp); mels=np.asarray(mels)

def jax_lp(f, confs):
    p={'f':jnp.asarray(f),'bonds':jnp.asarray(nn),'t':jnp.asarray(0.),'m':jnp.asarray(jnp.float64(0.)),'q':jnp.asarray(1.)}
    return np.asarray(fn(p, jnp.asarray(confs.astype(np.int8))))

for name, f in [('raw', np.ascontiguousarray(f0)), ('flipBcols', np.ascontiguousarray(f0*sgnB[None,:]))]:
    c = pair.Cell(N, nn, 1., f)
    o, rr, err = c.probe(X, pair.HOST)
    lp = jax_lp(f, X)
    ds=[]; dpair=[]
    for k in range(len(X)):
        el=0j
        base=lp[k]
        lpc = jax_lp(f, xp[k])
        for cidx in range(xp.shape[1]):
            if mels[k,cidx]==0: continue
            el += mels[k,cidx]*np.exp(lpc[cidx]-base)
        ds.append(abs(el-4*o[k,2]))
        if k<3:
            print(name, k, 'ver_of_jax', el, '4*pair', 4*o[k,2], 'jax phase', np.imag(lp[k]))
    print(name, 'max |ver(jax) - 4 pair|', max(ds))
