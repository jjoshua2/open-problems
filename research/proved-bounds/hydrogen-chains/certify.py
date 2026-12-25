"""Searches the certificate of a chain and saves it.

    python3 certify.py chain_22_O_R1.8_sto6g '[4, 7]' '[[0.3, 200], [0.1, 150]]' 40 [name of a stored search to start from]

[4, 7]: which three-body operators are used, see model.near; null for none. The steps are (penalty, iterations), the number after them counts the
polishing steps at the end. The solver's last state goes to build/NAME.npz, the certificate (positive matrices in even and odd blocks, lower
triangles in single precision) to certificates/NAME.npz if it is better than the one there. The start may have fewer operators, another
distance or fewer atoms; two names with a comma between them stand for the line through both distances."""
import json
import os
import re
import sys
import time
import model
import numpy as np
import proof
import solve

HERE = os.path.dirname(os.path.abspath(__file__))


def path(name): return os.path.join(HERE, "certificates", name + ".npz")
def state(name): return os.path.join(HERE, "build", name + ".npz")


def lists(blocks):
    """The orbital triples of the three-body operators, for proof.py."""
    ops = {b.kind: b.op for b in blocks}
    return dict(half=ops["H"][blocks[-2].singles:], more=ops["W"]) if "H" in ops else {}


def save(name, P, z):
    """The blocks of the pairs (Ds, Dt) are not needed: proof.py finds the best ones."""
    store(name, np.concatenate([x[np.tril_indices(len(x))] for x, l in zip(z, P.labels) if l[0] != "D"]), P.window or (0, 0))


def store(name, data, window):
    """Numbers in single precision with 19 instead of 23 binary digits, the four bytes of all numbers one after the other (compresses better)."""
    x = (data.astype(np.float32).view(np.uint32) + 8) >> 4 << 4
    np.savez_compressed(path(name) + ".part.npz", data=np.ascontiguousarray(x.view(np.uint8).reshape(-1, 4).T), window=np.array(window))
    os.replace(path(name) + ".part.npz", path(name))


def load(name, r, image):
    """The matrices on all operators, and the triples."""
    d = np.load(path(name), allow_pickle=False)
    window = d["window"] if d["window"].any() else None
    data = np.ascontiguousarray(d["data"].T).view(np.float32).ravel()
    blocks = [model.Block(k, r, image, window) for k in model.KINDS[2:] + (("H", "W") if window is not None else ())]
    out, at = [], 0
    for b in blocks:
        two = []
        for parity in (1, -1):
            n = len(b.half(parity)[0])
            m = np.zeros((n, n))
            m[np.tril_indices(n)] = data[at:at + n * (n + 1) // 2]
            at += n * (n + 1) // 2
            two.append(m + np.tril(m, -1).T)
        out.append(b.whole(*two))
    assert at == len(data)
    return out, lists(blocks)


def resume(name, P, S, rho):
    """The solver's variable from the stored state of a search. Blocks that the other search did not have start from its moments.
    From a shorter chain (one orbital per atom) every entry comes from operators at the same distances, see spread."""
    d = np.load(state(name))
    old = dict(zip(d["labels"], S.pieces(d["s"] + d["u"] / rho, d["size"])))
    r = int(re.search(r"chain_(\d+)_", name)[1])
    if r == P.N:
        G = S.split(S.const + S.A @ d["y"])
        return np.concatenate([(old[l] if l in old and len(old[l]) == n else g).ravel() for l, n, g in zip(P.labels, P.size, G)])
    w = []
    for b in P.blocks:
        small = model.Block(b.kind, r, np.arange(r)[::-1], P.window)
        M = spread(small, b, small.whole(old[b.kind + "+"], old[b.kind + "-"]), r, P.r)
        for parity in (1, -1):
            i, j, x, y = b.half(parity)
            w.append(sum(f[:, None] * M[np.ix_(k, l)] * g for k, f in ((i, x), (j, y)) for l, g in ((i, x), (j, y))).ravel())
    return np.concatenate(w)


def spread(small, big, M, r0, r):
    """A matrix on the operators of the chain with r atoms from the matrix M of r0 < r atoms. A pair of operators keeps its distances and its
    place near an end, otherwise it moves to the middle of the short chain, by an even number of atoms. If it is too long for the short
    chain, its largest gap is shortened by an even number."""
    X = np.where(big.op < 0, big.op[:, :1], big.op)
    n, m = X.shape
    i, j = (t.ravel() for t in np.meshgrid(np.arange(n), np.arange(n), indexing="ij"))
    Q = np.concatenate([X[i], X[j]], axis=1)
    order = np.argsort(Q, axis=1, kind="stable")
    Q = np.take_along_axis(Q, order, 1)
    left, right = Q[:, 0], r - 1 - Q[:, -1]
    gap = np.diff(Q, axis=1)
    cut = np.maximum(r - left - right - r0, 0)
    cut += cut % 2
    k = np.argmax(gap, axis=1)
    fine = cut < np.maximum(gap[np.arange(len(k)), k], 1)
    Q = Q - cut[:, None] * (np.arange(2 * m) > k[:, None])
    t = 2 * np.rint(np.clip((left - right + r - cut - r0) / 2, 0, r - cut - r0) / 2).astype(int)
    t = np.maximum(np.minimum(t, Q[:, 0]), Q[:, -1] - r0 + 1)
    out = np.empty_like(Q)
    np.put_along_axis(out, order, Q - t[:, None], 1)
    fine &= (out >= 0).all(axis=1) & (out < r0).all(axis=1)
    out[~fine] = 0
    power = r0**np.arange(m)
    table = np.full(r0**m, -1)
    table[small.op[small.singles:] @ power] = np.arange(small.singles, len(small.op))
    a, b = (np.where(w < big.singles, o[:, 0], table[o @ power]) for w, o in ((i, out[:, :m]), (j, out[:, m:])))
    fine &= (a >= 0) & (b >= 0)
    return np.where(fine, M[a, b], 0).reshape(n, n)


def search(name, window, steps, polish, start=None, log=print):
    t = time.time()
    N, e0, h, eri, (image, odd) = model.integrals(name)
    P = model.Relaxation(N, e0, h, eri, image, odd, window, log)
    S = solve.Solver(P, steps[0][0])
    low = lambda Z: proof.estimate(N, e0, h, eri, *P.whole(Z), **lists(P.blocks))
    w = None
    if start:
        starts = start.split(",")
        ws = [resume(x, P, S, steps[0][0]) for x in starts]
        w = ws[0]
        if len(ws) == 2:                                                  # on the line through the searches of two other distances
            R, a, b = (float(x.split("_R")[1].split("_")[0]) for x in (name, *starts))
            w = w + (R - a) / (b - a) * (ws[1] - w)
    log(f"ready after {time.time() - t:.0f} s", flush=True)
    for i, (rho, n) in enumerate(steps):
        if i:
            S.change(rho)
            w = S.w
        z, lam = S.run(n, w=w, every=max(n // 2, 1), floor=low, log=log)
        np.savez(state(name), s=S.s, u=S.u * S.rho, y=S.y, size=S.size, labels=np.array(P.labels))
    best = kept = -np.inf
    if os.path.exists(path(name)):                                        # a stored certificate is replaced only by a better one
        Z, triples = load(name, len(h), image)
        kept = proof.estimate(N, e0, h, eri, *Z, **triples)
        log(f"stored certificate: floor {kept:.6f}", flush=True)
    for i in range(0, polish, 10):
        z, lam = S.polish(z, lam, 10)
        p = S.split(S.positive(z))
        v = low(p)
        log(f"polish {i + 10}: floor {v:.6f}, {time.time() - t:.0f} s", flush=True)
        if v > max(best, kept):
            save(name, P, p)
        if v < best + 2e-6: break
        best = v
    return best


if __name__ == "__main__":
    search(sys.argv[1], json.loads(sys.argv[2]), json.loads(sys.argv[3]), int(sys.argv[4]), sys.argv[5] if len(sys.argv) > 5 else None)
