"""All symmetries of a box, and how much the copies of a state under them overlap.
python3 mix.py state.npz samples operations     random operations; overlap <Psi(x o g)/Psi(x)> with the sign of the spin amplitude (mixed.cpp)"""
import sys, itertools, numpy as np, wide, pair, signsearch
def symmetries(B):
    out = []; nn = {frozenset(b) for b in B.b}
    for p in itertools.permutations(range(3)):
        for s in itertools.product((1, -1), repeat=3):
            R = np.zeros((3, 3)); R[range(3), p] = s; Q = B.pos @ R.T
            for j in range(B.N):
                m = [B.ix.get(B.key(v)) for v in Q[:6] + B.pos[j] - Q[0]]
                if None in m: continue
                m = [B.ix.get(B.key(v)) for v in Q + B.pos[j] - Q[0]]
                if None in m or len(set(m)) < B.N: continue
                m = np.array(m)
                if all(frozenset((m[a], m[b])) in nn for a, b in B.b): out.append(m)
    return np.array(out)
if __name__ == "__main__":
    import mixfit
    z = np.load(sys.argv[1]); B = wide.Box(str(z["box"])); N = B.N; c = pair.Cell(N, B.b, 1., np.ascontiguousarray(z["f"].astype(float))); G = symmetries(B); k = np.random.default_rng(0).permutation(len(G))[:int(sys.argv[3])]; G = np.concatenate([np.arange(N)[None], G[k]]).astype(np.int32)
    xs = c.run(np.concatenate([z["x"]] * 2)[:32], pair.HOST, 3, 60, int(sys.argv[2]) // 32, 8, 0, mode=0)[3]; X = np.ascontiguousarray(xs.reshape(-1, N)); v = mixfit.versions(c, G, X); r = v[:, :, 1] * v[:, :1, 1] * np.exp(v[:, :, 0] - v[:, :1, 0]); m = r.mean(0); o = np.argsort(-np.abs(m)); print(len(G), "operations,", len(X), "samples; overlaps above 0.5:", (np.abs(m) > .5).sum(), "largest of the rest", np.round(m[o][np.abs(m[o]) < .5][:6], 4))
