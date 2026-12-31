"""What a trained state lacks on 4x4, 5+5 electrons: lacks.py U (needs tr_U.npy of train_exact.py, /tmp/A_U.npy of response_exact.py and the exact state psi_U.npy of ed.py, path below)"""
import sys, time, numpy as np
L_ = '/home/user/open-problems/research/gas-pair-amplitude/theory/lattice'; sys.path.insert(0, L_)
f = sys.argv[2] if len(sys.argv) > 2 else 'tr_%s.npy' % sys.argv[1]; sys.argv = sys.argv[:2]
from energy import *
import ed
M = np.load(f); X = np.load('/home/user/scratch/lattice/psi_%g.npy' % U); X /= np.linalg.norm(X); M /= np.linalg.norm(M); M *= np.sign(dot(M, X)); E0 = dot(X, H(X, U)); E = dot(M, H(M, U))
print('\nexact %.6f trained %.6f missing %.6f, 1-overlap^2 %.2e;  free pairs state missing %.6f, 1-ov^2 %.2e' % (E0, E, E - E0, 1 - dot(M, X)**2, dot(P2, H(P2, U)) - E0, 1 - dot(P2, X)**2))
# rank weights
def rw(M):
    F = full(M); A = S1.conj() @ F @ S1.conj().T; B = S1.conj() @ F @ D1.conj().T; C = D1.conj() @ F @ D1.conj().T; q = lambda z: (abs(z)**2).sum() / dot(F, F); return q(A[0, 0]), q(A[1:, 1:]), 2 * q(B[1:]), q(C)
print('weight of sea, pairs, triples (1+2), 2+2:  exact', np.round(rw(X), 5), ' trained', np.round(rw(M), 5), ' missing', np.array([q for q in rw(X * dot(X, M) - M)]))
g0 = E - E0; share = lambda e: '%.1f%%' % (100 * (E - e) / g0)
R = M / J; t2, t3, w0 = project(R); f3, g = formula(t2); tx, t3x, _ = project(X / J); tl2, tl3, _ = project(M); f1, g1 = formula(tl2)
print('trained/J: strength %.3f; slope of its triples on the formula %.3f, of the exact ones %.3f; correlation of missing triples with the formula %.3f, with own triples %.3f' % (g, (t3[mask] @ f3[mask]) / (f3[mask] @ f3[mask]), (t3x[mask] @ f3[mask]) / (f3[mask] @ f3[mask]), np.corrcoef((t3x - t3)[mask], f3[mask])[0, 1], np.corrcoef((t3x - t3)[mask], t3[mask])[0, 1]))
z0 = 1 / (S1[0].conj() @ full(R) @ S1[0].conj()).real
v = {'formula triples added, with J': J * v3(f3) * z0, 'triples replaced by the formula, with J': J * v3((f3 - t3) * mask) * z0, 'triples replaced by the exact ones, with J': J * v3((t3x - t3) * mask) * z0, 'pairs replaced by exact, with J': J * v2(tx - t2) * z0}
for k, w in v.items(): e, c, _, _ = linear([M, w]); print('%-46s closes %s, strength %.2f' % (k, share(e), c[1] / c[0]))
# conditioned hops: electron moves from s+a to s, given other electrons
occr = occ[reps].astype(float); hops = {}
for s in range(N):
    x, y = s % 4, s // 4
    for ia, q in enumerate((ed.site(x + 1, y), ed.site(x, y + 1), ed.site(x - 1, y), ed.site(x, y - 1))):
        k = np.where((occ[:, s] == 1) & (occ[:, q] == 0))[0]; new = ed.conf[k].copy(); new[new == s] = q; hops[s, ia] = (k, ed.at[(1 << new).sum(1)], parity_ := ed.parity(new))
def nbr(s, ia): x, y = s % 4, s // 4; return (ed.site(x + 1, y), ed.site(x, y + 1), ed.site(x - 1, y), ed.site(x, y - 1))[ia]
FM = full(M)
def swap(Q): return full(Q).T[:, reps]                          # state with the spins exchanged (trained state is even)
sg0 = np.sign(dot(swap(M), M)); print('spin exchange parity', dot(swap(M), M))
def upmove(W):                                                    # W(s, ia, q) -> weights over representative downs
    out = np.zeros_like(M)
    for (s, ia), (k, a2, p) in hops.items(): out[k] += (p[:, None] * M[a2]) * W(s, ia)[None]
    return out + sg0 * swap(out)
def upmove_like(Wl):
    out = np.zeros_like(M)
    for (s, ia), (k, a2, p) in hops.items(): out[k] += p[:, None] * M[a2] * Wl(s, ia)[k][:, None]
    return out + sg0 * swap(out)
rel = lambda s, o: ed.site(s % 4 + o % 4, s // 4 + o // 4); rotc = [lambda x, y: (x, y), lambda x, y: (-y, x), lambda x, y: (-x, -y), lambda x, y: (y, -x)]
def place(s, ia, o):                                               # offset o in the frame of the hop direction
    x, y = o % 4, o // 4; dx, dy = rotc[ia](x, y); return ed.site(s % 4 + dx, s // 4 + dy)
mir = lambda o: ed.site(o % 4, -(o // 4)); cl1 = sorted({min(o, mir(o)) for o in range(16)}); cl2 = sorted({min(tuple(sorted((o, p))), tuple(sorted((mir(o), mir(p))))) for o in range(16) for p in range(o)})
one = [upmove(lambda s, ia: sum(occr[:, place(s, ia, q)] for q in {o, mir(o)})) for o in cl1]
onel = [upmove_like(lambda s, ia: sum(occ[:, place(s, ia, q)] for q in {o, mir(o)}).astype(float)) for o in cl1 if o > 1]
den = [o * M for o in O]
def solve(name, V, ret=False):
    e, c, _, _ = linear([M] + V); print('%-70s %3d numbers, closes %s  (%.0f s)' % (name, len(V), share(e), time.time() - t0), flush=True)
    if ret: Q = c[0] * M + sum(a * v for a, v in zip(c[1:], V)); return Q / np.linalg.norm(Q)

def gsolve(Vs, base=None):                                          # exact lowest state in the span, single precision store
    n = len(Vs); HV = np.empty_like(Vs)
    for a in range(n): HV[a] = H(Vs[a].reshape(M.shape).astype(float), U).ravel()
    S = np.array([[float(np.dot(Vs[a], Vs[b])) if b <= a else 0 for b in range(n)] for a in range(n)]); h = np.array([[float(np.dot(HV[a], Vs[b])) if b <= a else 0 for b in range(n)] for a in range(n)]); S += np.tril(S, -1).T; h += np.tril(h, -1).T
    d = np.sqrt(np.diag(S)); d[d == 0] = 1; S /= np.outer(d, d); h /= np.outer(d, d); w, z = np.linalg.eigh(S); 
    for cut in (1e-4, 1e-5): kk_ = w > cut; Xx = z[:, kk_] / np.sqrt(w[kk_]); ev, y = np.linalg.eigh(Xx.T @ h @ Xx); print('   cut %.0e keeps %d: closes %s' % (cut, kk_.sum(), share(ev[0])), flush=True)
    c = (Xx @ y[:, 0]) / d; Q = np.tensordot(c, Vs, 1).reshape(M.shape).astype(float); return Q / np.linalg.norm(Q)
Rr = np.load('/tmp/A_%g.npy' % U); Rr = Rr[(abs(Rr).max(1) > 0)]; Rr = np.concatenate([M.ravel()[None].astype(np.float32), Rr]); print('real two-body response,', len(Rr) - 1, 'numbers'); MR = gsolve(Rr); MR *= np.sign(dot(MR, X)); ER = dot(MR, H(MR, U)); np.save('rs_%g.npy' % U, MR); del Rr
print('trained missing %.6f, with response missing %.6f, closes %s; 1-ov^2 %.2e; %.0f s' % (g0, ER - E0, share(ER), 1 - dot(X, MR)**2, time.time() - t0)); print('   weights missing after it (sea, pairs, 1+2, 2+2)', np.array([q for q in rw(X * dot(X, MR) - MR)]))
M = MR; FM = full(M); g0 = ER - E0; E = ER; sg0 = np.sign(dot(swap(M), M)); print('--- shares are now of what the state with response misses')
one = [upmove(lambda s, ia: sum(occr[:, place(s, ia, q)] for q in {o, mir(o)})) for o in cl1]; onel = [upmove_like(lambda s, ia: sum(occ[:, place(s, ia, q)] for q in {o, mir(o)}).astype(float)) for o in cl1 if o > 1]; den = [o * M for o in O]
R = M / J; t2, t3, w0 = project(R); f3, g = formula(t2); z0 = (S1[0].conj() @ full(R) @ S1[0].conj()).real
print('triples of the state against the exact ones: slope %.3f, correlation of missing ones with formula %.3f' % ((t3[mask] @ t3x[mask]) / (t3x[mask] @ t3x[mask]), np.corrcoef((t3x - t3)[mask], f3[mask])[0, 1]))
solve('formula triples added, with J', [J * v3(f3) * z0]); solve('triples replaced by the formula', [J * v3((f3 - t3) * mask) * z0]); solve('triples replaced by the exact ones', [J * v3((t3x - t3) * mask) * z0]); solve('pairs replaced by the exact ones', [J * v2(tx - t2) * z0])
Fq = np.zeros((4, 4)); nq = np.zeros((4, 4))
for x_, y_, i, a, j, b in pairs: q = tuple((K[a] - K[i]) % 4); Fq[q] += t2[x_, y_]; nq[q] += 1
fr = np.fft.fft2(np.where(nq > 0, Fq / np.maximum(nq, 1), 0.)).real; fr = np.array([fr[o % 4, o // 4] for o in range(16)])
def Wf(s, ia):
    q = nbr(s, ia); d = np.array([fr[ed.site(r % 4 - q % 4, r // 4 - q // 4)] - fr[ed.site(r % 4 - s % 4, r // 4 - s // 4)] for r in range(16)]); return (occr @ d)**2 - occr @ d**2
solve('formula as backflow', [upmove(Wf)])
A = den + one + onel; K0 = move  if 'move' in globals() else None
solve('two-electron terms once more', A); solve('  densities only', den); solve('  hops conditioned on unlike', one); solve('  hops conditioned on like', onel); solve('  densities and hops conditioned on unlike', den + one)
h1 = H(M, U); bare = upmove(lambda s, ia: np.ones(ed.nr)); db = ed.dbl * M
solve('  one Lanczos step (H)', [h1]); solve('  kinetic energy and double occupancy apart', [bare, db]); 
def hk(s, ia, w): 
    q = nbr(s, ia); return occr[:, s] * w[0] + occr[:, q] * w[1] + occr[:, s] * occr[:, q] * w[2]
near = [upmove(lambda s, ia: occr[:, s]), upmove(lambda s, ia: occr[:, nbr(s, ia)]), upmove(lambda s, ia: occr[:, s] * occr[:, nbr(s, ia)])]
solve('  kinetic energy split by double occupancy at the two ends', [bare] + near); solve('  the same and double occupancy', [bare, db] + near)
print('%.0f s' % (time.time() - t0))
