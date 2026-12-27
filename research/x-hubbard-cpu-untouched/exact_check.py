"""Exact check of the C++ engine against the verifier's Hubbard Hamiltonian, small cells only (2x3, 3x3).
Uses the verifier's connected elements (sparse); never builds a dense matrix."""
import sys, struct, resource
resource.setrlimit(resource.RLIMIT_AS, (6_000_000_000, 6_000_000_000))  # address space incl. mapped libs; RSS checked below
import numpy as np
sys.path.insert(0, "/workspace/hubbard/verifier-rs26")
from qrec_verify import hamiltonians as Hm
from netket.operator.fermion import create

def load(p):
    b = open(p, 'rb').read()
    Lx, Ly, Ns, Nf = struct.unpack('4i', b[:16]); n = struct.unpack('i', b[16:20])[0]
    v = np.frombuffer(b[20:20+8*n])
    npair = Ns*(Ns-1)//2
    g = v[0]
    vc = np.zeros((Ns, Ns)); vs = np.zeros((Ns, Ns)); p = 0
    for i in range(Ns):
        for j in range(i+1, Ns):
            vc[i, j] = vc[j, i] = v[1+p]; vs[i, j] = vs[j, i] = v[1+npair+p]; p += 1
    orb = [v[1+2*npair:1+2*npair+Nf*Ns].reshape(Nf, Ns), v[1+2*npair+Nf*Ns:].reshape(Nf, Ns)]
    return Lx, Ly, Ns, Nf, g, vc, vs, orb

pfile, dump, lx, ly, bx, by, U, t2 = sys.argv[1:9]
lx, ly, U, t2 = int(lx), int(ly), float(U), float(t2)
assert lx*ly <= 9, "exact checks only on <= 9 sites"
Lx, Ly, Ns, Nf, g, vc, vs, orb = load(pfile)
hi, H, _ = Hm.hubbard(lx, ly, Nf, Nf, U, 1.0, t2, (bx, by), jax_operator=False)
lay = {}
for sz in (-1, 1):
    for i in range(Ns):
        lay[(i, sz)] = int(list(create(hi, i, sz).terms)[0][0][0])
states = np.asarray(hi.all_states())
index = {tuple(int(x) for x in s): k for k, s in enumerate(states)}
def amp(od, ou):
    sd = list(np.where(od)[0]); su = list(np.where(ou)[0])
    a, ld = np.linalg.slogdet(orb[0][:, sd]); b, lu = np.linalg.slogdet(orb[1][:, su])
    n = od + ou; sp = ou - od
    J = g*np.dot(od, ou) + 0.5*n@vc@n + 0.5*sp@vs@sp
    return a*b*np.exp(ld+lu+J)
psi = np.zeros(len(states))
for k, st in enumerate(states):
    od = np.array([st[lay[(i, -1)]] for i in range(Ns)]); ou = np.array([st[lay[(i, 1)]] for i in range(Ns)])
    if od.sum() != Nf or ou.sum() != Nf:
        continue
    psi[k] = amp(od, ou)
worst = 0.0; n = 0; E_num = 0.0; E_den = 0.0
for ln in open(dump).read().splitlines():
    t = ln.split()
    if t[0] != 'CONF':
        continue
    vals = list(map(int, t[1:1+2*Ns]))
    st = np.zeros(2*Ns, dtype=states.dtype)
    for i in range(Ns):
        st[lay[(i, -1)]] = vals[i]; st[lay[(i, 1)]] = vals[Ns+i]
    xp, mels = H.get_conn_padded(st[None, :])
    xp = np.asarray(xp)[0]; mels = np.asarray(mels)[0]
    acc = 0.0
    for x2, m in zip(xp, mels):
        k2 = index.get(tuple(int(v) for v in x2))
        if k2 is None or m == 0:
            continue
        acc += m * psi[k2]
    k = index[tuple(int(v) for v in st)]
    El = acc / psi[k]
    worst = max(worst, abs(El - float(t[-1]))); n += 1
# exact variational energy over the sector via connected elements
for k, st in enumerate(states):
    if psi[k] == 0:
        continue
    xp, mels = H.get_conn_padded(st[None, :])
    xp = np.asarray(xp)[0]; mels = np.asarray(mels)[0]
    acc = 0.0
    for x2, m in zip(xp, mels):
        k2 = index.get(tuple(int(v) for v in x2))
        if k2 is not None:
            acc += m * psi[k2]
    E_num += psi[k] * acc; E_den += psi[k]**2
print(f"exact variational E = {E_num/E_den:.12f}  per site {E_num/E_den/Ns:.12f}")
print(f"local energy max |verifier - cpp| over {n} configs = {worst:.3e}")
print(f"peak RSS MB {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024:.0f}")
