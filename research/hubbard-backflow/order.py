"""Charge and spin order of a cbf state: order.py state.npz out.npz chains samples thin burn seed. Starts from the stored walkers unless burn < 0 (then random, |burn| sweeps).
Saved per block of chains: n_i, holes, doublons, C_ab = <Sx Sx + Sy Sy>, <Sz Sz>, hole-hole, and along lines of constant x the same spin correlation with the parity of the sites
without a spin in between, split by how many there are."""
import sys, time, numpy as np, cbf, obs
def main(path, out, nc, ns, thin, burn, seed, nb=16, hmax=6):
    st, d = cbf.load(path); g = st.geo; L, lx, ly = g.L, g.lx, g.ly; t0 = time.time(); oc, oe, _, _ = obs.sample(st, nc, ns, thin, abs(burn), seed, d["x"] if burn >= 0 and "x" in d else None)
    a, b = np.triu_indices(L, 1); pr = np.stack([a, b], 1); t1 = time.time(); idx = np.arange(L).reshape(lx, ly); keys = ("n", "h", "D", "C", "Z", "HH", "S", "W", "Ch", "Ph", "eO"); R = {k: [] for k in keys}
    for q in np.array_split(np.arange(nc), nb):
        x = oc[:, q].reshape(-1, L).copy(); m = len(x); n = (x & 1) + (x >> 1); s = (x & 1) * 1. - (x >> 1); h = (x == 0) * 1.; f = np.zeros((m, L, L), np.float32); v = obs.flip(st, x, pr); f[:, a, b] = v; f[:, b, a] = v
        e = oe[:, q].ravel(); R["n"].append(n.mean(0)); R["h"].append(h.mean(0)); R["D"].append((x == 3).mean(0)); R["C"].append(f.mean(0)); R["Z"].append(s.T @ s / m / 4); R["HH"].append(h.T @ h / m)
        # lines: spinless sites strictly between i and i + d going +y
        em = (n != 1).reshape(m, lx, ly); c2 = np.concatenate([np.zeros((m, lx, 1), int), np.cumsum(np.concatenate([em, em], 2), 2)], 2); fl = f.reshape(m, lx, ly, lx, ly)[:, np.arange(lx), :, np.arange(lx), :].transpose(1, 0, 2, 3)     # (m, lx, y, y')
        S = np.zeros((ly, ly)); W = np.zeros((ly, ly)); Ch = np.zeros((hmax, ly, ly)); Ph = np.zeros((hmax, ly, ly))
        for dd in range(1, ly):
            y = np.arange(ly); k = c2[:, :, y + dd] - c2[:, :, y + 1]; z = fl[:, :, y, (y + dd) % ly]; sg = 1 - 2 * (k % 2); S[y, dd] = (z * sg).mean((0, 1)); W[y, dd] = sg.mean((0, 1)); both = ~em[:, :, y] & ~em[:, :, (y + dd) % ly]
            for j in range(hmax): Ch[j, y, dd] = (z * (k == j)).mean((0, 1)); Ph[j, y, dd] = ((k == j) & both).mean((0, 1))
        for k_, v_ in (("S", S), ("W", W), ("Ch", Ch), ("Ph", Ph), ("eO", np.array([e.mean()]))): R[k_].append(v_)
    np.savez(out, geo=[lx, ly, g.lam], U=st.U, N=st.N, e=oe.astype(np.float32), conf=oc if L * nc * ns < 4e7 else oc[:1], **{k: np.array(v, np.float32) for k, v in R.items()}); print(path, "E", oe.mean().round(5), "sampling", round(t1 - t0), "s, exchange", round(time.time() - t1), "s")
if __name__ == "__main__": main(*sys.argv[1:3], *map(int, sys.argv[3:8]))
