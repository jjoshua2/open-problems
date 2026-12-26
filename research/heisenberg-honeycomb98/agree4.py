import sys, json, numpy as np
sys.path.insert(0, '/workspace/x_dense_3d_14_38/verifier1143')
sys.path.insert(0, 'repo/research/lattice-energy-factor')
import pair
from qrec_verify import hamiltonians as HH
inst = json.load(open('/workspace/x_dense_3d_14_38/verifier1143/instances/Heisenberg/honeycomb-7x7_98_P.json'))
H = HH.build(inst).hamiltonian
g = np.load('geom.npz'); nn = g['nn'].astype(np.int32); sub = g['sub']; N = 98
hop = np.zeros((N, N))
for i, j in nn: hop[i, j] = hop[j, i] = -1.0
e, v = np.linalg.eigh(hop)
f0 = v[:, :N//2] @ v[:, :N//2].T
sgnM = np.where(sub == 0, 1.0, -1.0)
fM = np.ascontiguousarray(f0 * sgnM[None, :])
rng = np.random.default_rng(11)
X = np.array([rng.permutation(np.repeat([1, -1], N // 2)) for _ in range(24)], np.int32)
c = pair.Cell(N, nn, 1.0, fM)
o, r, err = c.probe(X, pair.HOST)
xp, mels = H.get_conn_padded(X.astype(np.int8))
xp = np.asarray(xp); mels = np.asarray(mels)
def amp(conf):
    up = np.where(conf > 0)[0]; dn = np.where(conf < 0)[0]
    return np.linalg.det(fM[np.ix_(up, dn)])
maxd = 0; sign_ok = 0; log_ok = 0
for k in range(len(X)):
    p0 = amp(X[k])
    el = sum(mels[k, c] * amp(xp[k, c]) / p0 for c in range(xp.shape[1]) if mels[k, c] != 0)
    d = abs(el - 4 * o[k, 2]); maxd = max(maxd, d)
    up = np.where(X[k] > 0)[0]
    marsh = (-1) ** int(np.sum(sub[up] == 0))
    sign_ok += int(np.sign(p0) == marsh) and int(o[k, 1] == np.sign(p0))
    log_ok += abs(o[k, 0] - np.log(abs(p0))) < 1e-8
print('configs', len(X), 'max |E_verifier - 4 E_pair|', maxd)
print('Marshall sign matches det and pair sign:', sign_ok, '/', len(X), 'log|psi| matches', log_ok)
print('probe rebuild err max', err.max())
print('sample E_L Pauli', [round(float(4*o[k,2]), 4) for k in range(4)])
# sublattice definition: basis index parity. Confirm A sites are basis 0.
print('sub counts', np.bincount(sub))
