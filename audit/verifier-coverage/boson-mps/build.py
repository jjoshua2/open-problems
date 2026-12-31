"""A finite state from the unit cell of an infinite one. numpy, h5py and the verifier's adapters only.

    python build.py CELL.npz SITES K OUT.h5 INSTANCE VERIFIER [ENERGY]     matrix product state file
    python build.py CELL.npz SITES 1 OUT.bin INSTANCE VERIFIER             parameters of open/state.c

psi = sum_a <a| B_0 B_1 .. B_(n-1) |a>, a over the K largest Schmidt states of a cell boundary: K = 1 is an open chain, all of them a ring.
Bond states of the file are pairs (a, b). On an antiperiodic chain with an even number of electrons the ring needs no extra sign."""
import sys; import numpy as np

def tensors(cell, sites, K):
    keep = np.argsort(-cell["schmidt"])[:K]
    B, n, out, made = [cell[f"B{i}"] for i in range(len(cell.files) - 1)], 2 * sites, [], {}
    for k in range(n):
        A = B[k % len(B)]; l, d, r = A.shape
        if k == 0: T = A[keep].transpose(1, 0, 2).reshape(1, d, K * r)
        elif k == n - 1: T = np.stack([A[:, :, a] for a in keep]).reshape(K * l, d, 1)
        elif k % len(B) in made: T = made[k % len(B)]
        else:
            T = np.zeros((K, l, d, K, r))
            for a in range(K): T[a, :, :, a, :] = A
            T = made[k % len(B)] = T.reshape(K * l, d, K * r)
        out.append(T)
    return out, int(keep[0])

if __name__ == "__main__":
    src, sites, K, dst, iid, tree = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), *sys.argv[4:7]
    cell = np.load(src); ts, first = tensors(cell, sites, K)
    if dst.endswith(".h5"):
        sys.path.insert(0, tree)
        from adapters.mps_numpy import write_mps
        write_mps(dst, ts, [x for i in range(sites) for x in (i, sites + i)], "electron-phonon-split", instance_id=iid,
                  energy=float(sys.argv[7]) if len(sys.argv) > 7 else None)
    else:
        c = (len(cell.files) - 1) // 2; B = [cell[f"B{i}"] for i in range(2 * c)]; X = B[0].shape[0]
        A = [np.einsum("asb,bmc->msac", e, p).reshape(-1, X, X) for e, p in zip(B[::2], B[1::2])]
        end = np.zeros(X); end[first] = 1
        with open(dst, "wb") as f:
            np.array([sites, X, c, A[0].shape[0] // 4], np.int64).tofile(f); end.tofile(f); end.tofile(f); np.array(A).tofile(f)
