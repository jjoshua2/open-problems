"""Best multiplet choice under the verifier's cost: alloc.py INSTANCE_ID SPEC.npz TFLOP"""
import sys, json, numpy as np
import os; sys.path.insert(0, os.environ.get('QMBL_VERIFIER', '/home/claude/verifier')); from qrec_verify import mps as VM
iid, f, lim = sys.argv[1], sys.argv[2], float(sys.argv[3]); inst = json.load(open(f"{os.environ.get('QMBL_DATA', '/home/claude/pub/qmbl/data')}/{iid}.json")); N = inst['n_sites']
z = np.load(f); rec = z['rec']; order = z['order']; mpo = VM.build_mpo(inst, order); basis = VM.hamiltonian_terms(inst, None)[0]; dp = VM.BASES[basis]
S = []
for k in range(N+1):
    r = rec[rec[:, 0] == k]; r = r[np.argsort(-r[:, 3])]; g = r[:, 2]+1; S.append((r[:, 3], np.cumsum(g), np.cumsum(g*r[:, 3]), r))
def cost(n): return VM.cost_estimate([1]+n[1:N]+[1], mpo.bond_dims, dp)
def cut(lam, p):                       # keep eigenvalues above lam * chi^p (the bond's own size)
    n, w, m = [1], 0., [1]
    for k in range(1, N):
        ev, c, cw, _ = S[k]; keep = np.nonzero(ev >= lam*(c/1000.)**p)[0]; j = keep[-1] if len(keep) else 0
        n.append(int(c[j])); m.append(j+1); w += cw[-1]-cw[j]
    return n, w, m
for p in (0, 1, 2, 3):
    lo, hi = 1e-14, 1e-3
    for _ in range(45):
        mid = (lo*hi)**.5
        if cost(cut(mid, p)[0])['tflop_energy'] > lim: lo = mid
        else: hi = mid
    n, w, m = cut(hi, p); print(f'p={p} total dropped {w:.3e} max per bond chi {max(n)} multiplets {max(m)} cost {cost(n)["tflop_energy"]:.0f}')
    if p == 2: json.dump({'chi': [int(v) for v in n], 'mult': [int(v) for v in m]+[1], 'lam': hi}, open(f.replace('.npz', '.alloc-state.json'), 'w'))
for D in (400, 700, 750, 1000):       # uniform number of multiplets, by per-state and by per-multiplet weight
    n, w = [1], 0.; n2, w2 = [1], 0.
    for k in range(1, N):
        ev, c, cw, r = S[k]; j = min(D, len(c))-1; n.append(int(c[j])); w += cw[-1]-cw[j]
        x = (r[:, 2]+1)*r[:, 3]; o = np.argsort(-x)[:D]; n2.append(int((r[o, 2]+1).sum())); w2 += x.sum()-x[o].sum()
    print(D, f'by state: chi {max(n)} dropped {w:.3e} cost {cost(n)["tflop_energy"]:.0f}; by multiplet: chi {max(n2)} dropped {w2:.3e} cost {cost(n2)["tflop_energy"]:.0f}')
for chi in (3072,):
    w = 0.; n = [1]
    for k in range(1, N): ev, c, cw, r = S[k]; j = np.searchsorted(c, chi, 'right')-1; w += cw[-1]-cw[j]; n.append(int(c[j]))
    print('uniform chi', chi, f'dropped {w:.3e} cost {cost(n)["tflop_energy"]:.0f}')
def cutm(lam, p):                      # the same with block2's choice: multiplets by their total weight
    n, w, m = [1], 0., [1]
    for k in range(1, N):
        g = S[k][3][:, 2]+1; x = g*S[k][0]; o = np.argsort(-x); c = np.cumsum(g[o]); xs = x[o]
        keep = np.nonzero(xs/3 >= lam*(c/1000.)**p)[0]; j = keep[-1] if len(keep) else 0
        n.append(int(c[j])); m.append(int(j+1)); w += xs[j+1:].sum()
    return n, w, m+[1]
lo, hi = 1e-14, 1e-3
for _ in range(45):
    mid = (lo*hi)**.5
    if cost(cutm(mid, 2)[0])['tflop_energy'] > lim: lo = mid
    else: hi = mid
n, w, m = cutm(hi, 2); print(f'by multiplet: dropped {w:.3e} chi {max(n)} multiplets {max(m)} cost {cost(n)["tflop_energy"]:.0f}')
json.dump({'chi': n, 'mult': m, 'lam': hi}, open(f.replace('.npz', '.alloc.json'), 'w')); print(m)
