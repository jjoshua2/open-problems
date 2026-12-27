import array
"""Reference t-J Hamiltonian in the verifier's convention, built independently with numpy.
config code per site: 0 hole, 1 up, 2 down. Orbital order for signs: down orbitals 0..N-1, up orbitals N..2N-1."""
import json, sys, itertools
import numpy as np
import scipy.sparse as sp

VER = "/workspace/hubbard/verifier-rs26"

def cluster(inst):
    sys.path.insert(0, VER)
    from qrec_verify import tj
    return tj.cluster(inst), tj.params(inst)

def load(iid):
    return json.load(open(f"/workspace/hubbard/qmbl/data/{iid}.json"))

def orb(site, spin, N):
    # spin: 1 up, 2 down
    return site if spin == 2 else N + site

def jw_sign(conf, o, N):
    """(-1)^(occupied orbitals below o)"""
    s = 0
    for p in range(N):
        if conf[p] == 2 and p < o: s += 1
        if conf[p] == 1 and N + p < o: s += 1
    return 1 - 2 * (s % 2)

def apply_ops(conf, ops, N):
    """ops applied right to left; each (kind, orbital). returns (newconf, sign) or None"""
    c = list(conf); sign = 1
    for kind, o in reversed(ops):
        site = o % N; spin = 2 if o < N else 1
        if kind == 'c':
            if c[site] != spin: return None
            sign *= jw_sign(c, o, N); c[site] = 0
        else:
            if c[site] != 0: return None
            sign *= jw_sign(c, o, N); c[site] = spin
    return tuple(c), sign

def basis(N, n_up, n_dn):
    out = []
    for ups in itertools.combinations(range(N), n_up):
        rest = [i for i in range(N) if i not in ups]
        for dns in itertools.combinations(rest, n_dn):
            c = [0]*N
            for i in ups: c[i] = 1
            for i in dns: c[i] = 2
            out.append(tuple(c))
    return out

def hamiltonian(N, bonds, J, n_up, n_dn, t=1.0):
    B = basis(N, n_up, n_dn)
    idx = {c: k for k, c in enumerate(B)}
    rows, cols, vals = array.array('i'), array.array('i'), array.array('d')
    for k, c in enumerate(B):
        for i, j in bonds:
            # diagonal -J/2 for antiparallel
            if c[i] and c[j] and c[i] != c[j]:
                rows.append(k); cols.append(k); vals.append(-0.5 * J)
            for spin in (1, 2):
                for p, q in ((i, j), (j, i)):
                    # -t c+_p c_q  (projected)
                    r = apply_ops(c, [('d', orb(p, spin, N)), ('c', orb(q, spin, N))], N)
                    if r is not None:
                        rows.append(idx[r[0]]); cols.append(k); vals.append(-t * r[1])
            # exchange J/2 S+_i S-_j + h.c. = J/2 c+_iup c_idn c+_jdn c_jup + ...
            for (a, b) in ((i, j), (j, i)):
                # move up from b to a, down from a to b: c+_a,up c_a,dn c+_b,dn c_b,up
                ops = [('d', orb(a, 1, N)), ('c', orb(a, 2, N)), ('d', orb(b, 2, N)), ('c', orb(b, 1, N))]
                r = apply_ops(c, ops, N)
                if r is not None:
                    rows.append(idx[r[0]]); cols.append(k); vals.append(0.5 * J * r[1])
    H = sp.csr_matrix((vals, (rows, cols)), shape=(len(B), len(B)))
    return H, B, idx
