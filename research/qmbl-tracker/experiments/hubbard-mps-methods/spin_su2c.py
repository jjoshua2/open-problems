"""SU(2) DMRG (block2) for QMBL J1-J2 / Heisenberg / Shastry-Sutherland instances.
Derived from dmrg/dmrg_b2.py of https://github.com/Yiannosste/qmbl-agent (Apache-2.0); the export is theirs.
Changes: choice of site order, sweeps until the energy settles, a pinned start, discarded weight in the log,
nearest-neighbour correlations along both axes.
usage: spin_su2.py INSTANCE.json OUTDIR D1,D2,... [--order snake|snakeT|hilbert|diag|file.json] [--tol 1e-5] [--export D,...]"""
import argparse, json, os, sys, time
import numpy as np, h5py
V = os.environ.get("QMBL_VERIFIER", "verifier"); sys.path[:0] = [V, os.path.join(V, "adapters")]
from qrec_verify import mps as VM
from pyblock2.driver.core import DMRGDriver, SymmetryTypes
from pyblock2.algebra.io import MPSTools

ap = argparse.ArgumentParser()
ap.add_argument("inst"); ap.add_argument("out"); ap.add_argument("Ds")
ap.add_argument("--order", default="snake"); ap.add_argument("--tol", type=float, default=2e-5, help="stop a stage when a sweep gains less (total, S units)")
ap.add_argument("--max-sweeps", type=int, default=24); ap.add_argument("--first-sweeps", type=int, default=10)
ap.add_argument("--threads", type=int, default=8); ap.add_argument("--mem", type=float, default=3.0)
ap.add_argument("--export", default=""); ap.add_argument("--restart", action="store_true"); ap.add_argument("--seed", type=int, default=1)
ap.add_argument("--pin", choices=("x", "y"), help="first stage: warm up with this axis' nearest-neighbour bonds strengthened, to select one stripe orientation")
ap.add_argument("--pin-strength", type=float, default=0.3); ap.add_argument("--noise", type=float, default=1e-5, help="noise of the later stages")
a = ap.parse_args()
inst = json.load(open(a.inst)); N = inst["n_sites"]; os.makedirs(a.out, exist_ok=True); L = int(round(N ** 0.5))

def site_order(name):
    if name.endswith(".json"): return json.load(open(name))
    sq = [(x, y) for x in range(L) for y in range(L)]
    if name == "snake": p = [(x, y if x % 2 == 0 else L - 1 - y) for x, y in sq]
    elif name == "snakeT": p = [(y if x % 2 == 0 else L - 1 - y, x) for x, y in sq]
    elif name == "diag": p = sorted(sq, key=lambda t: (t[0] + t[1], t[0] if (t[0] + t[1]) % 2 else -t[0]))
    elif name == "chilbert":
        n = 1
        while n < L: n *= 2
        def d2xy2(d):
            x = y = 0; s = 1; dd = d
            while s < n:
                rx = 1 & (dd // 2); ry = 1 & (dd ^ rx)
                if ry == 0:
                    if rx == 1: x, y = s - 1 - x, s - 1 - y
                    x, y = y, x
                x += s * rx; y += s * ry; dd //= 4; s *= 2
            return x, y
        ov = []
        for idx in range(n * n):
            cx, cy = d2xy2(idx)
            if cx < L and cy < L: ov.append((cx, cy))
        p = ov
        return [x * L + y for x, y in p]
    elif name == "hilbert":
        assert L & (L - 1) == 0
        def d2xy(d):
            x = y = 0; s = 1
            while s < L:
                rx = 1 & (d // 2); ry = 1 & (d ^ rx)
                if ry == 0:
                    if rx == 1: x, y = s - 1 - x, s - 1 - y
                    x, y = y, x
                x += s * rx; y += s * ry; d //= 4; s *= 2
            return x, y
        p = [d2xy(d) for d in range(N)]
    return [x * L + y for x, y in p]

order = site_order(a.order); assert sorted(order) == list(range(N)); pos = {s: k for k, s in enumerate(order)}
basis, onsite, pairs = VM.hamiltonian_terms(inst); assert basis == "spin-half" and not onsite
driver = DMRGDriver(scratch=os.path.abspath(a.out) + "/scratch", symm_type=SymmetryTypes.SU2, n_threads=a.threads, stack_mem=int(a.mem * 2**30))
driver.bw.b.Random.rand_seed(a.seed)
driver.initialize_system(n_sites=N, heis_twos=1, spin=0)
def build(pin=None):
    b = driver.expr_builder()
    for i, j, kind, c in pairs:
        assert kind == "heis"; ax = {L: "x", 1: "y"}.get(abs(i - j))
        b.add_term("(T+T)0", sorted([pos[i], pos[j]]), -np.sqrt(3) / 2 * c * (1 + a.pin_strength * bool(pin and ax == pin)))
    return driver.get_mpo(b.finalize(adjust_order=False), iprint=0)
mpo = build(); t0 = time.time()

def export(ket, D, e_ss):
    z = driver.adjust_mps(driver.mps_change_to_sz(driver.copy_mps(ket, tag="EXPC"), "EXPZ"), dot=1)[0]
    m = MPSTools.from_block2(z); tz = lambda q: int(q.twos)
    dims = [dict() for _ in range(N + 1)]; dims[0][0] = 1; dims[N][0] = 1; T = []
    for k in range(N):
        blocks = []
        for blk in m.tensors[k].blocks:
            q, r = blk.q_labels, np.asarray(blk.reduced)
            if k == 0: ql, qp, qr = 0, tz(q[0]), tz(q[1]); r = r.reshape(1, r.shape[-1])
            elif k == N - 1: ql, qp, qr = tz(q[0]), tz(q[1]), 0; r = r.reshape(r.shape[0], 1)
            else: ql, qp, qr = tz(q[0]), tz(q[1]), tz(q[2]); r = r.reshape(r.shape[0], r.shape[-1])
            assert ql + qp == qr
            for bd, qq, d in ((k, ql, r.shape[0]), (k + 1, qr, r.shape[1])): assert dims[bd].setdefault(qq, d) == d
            blocks.append((ql, qp, qr, r))
        T.append(blocks)
    offs = []
    for d in dims:
        o, c = {}, 0
        for q in sorted(d): o[q] = c; c += d[q]
        offs.append((o, c))
    path = f"{a.out}/state_D{D}.h5"
    with h5py.File(path + ".tmp", "w") as f:
        f.attrs.update({"format": "qmbl-mps", "format_version": 1, "local_basis": "spin-half", "n_sites": N, "instance_id": inst["instance_id"],
                        "energy": float(4 * e_ss), "producer": f"block2 SU(2) DMRG, D={D} multiplets, order {a.order}, converted to Sz basis"})
        f.create_dataset("site_order", data=np.asarray(order, dtype=np.int64)); g = f.create_group("tensors")
        for k in range(N):
            A = np.zeros((offs[k][1], 2, offs[k + 1][1]))
            for ql, qp, qr, r in T[k]:
                l, rr = offs[k][0][ql], offs[k + 1][0][qr]; A[l:l + r.shape[0], 0 if qp == 1 else 1, rr:rr + r.shape[1]] = r
            g.create_dataset(str(k), data=A, compression="gzip", compression_opts=4, shuffle=True)
    os.replace(path + ".tmp", path); return max(c for _, c in offs), os.path.getsize(path) / 1e6

ket = driver.load_mps(tag="KET") if a.restart else None; exports = {int(x) for x in a.export.split(",") if x}
for D in (int(x) for x in a.Ds.split(",")):
    first = ket is None
    if first: ket = driver.get_random_mps(tag="KET", bond_dim=D, nroots=1)
    warm = a.first_sweeps if first else 3
    noises = ([1e-4] * (warm - 3) + [1e-5] * 3) if first else [a.noise] * 3
    if first and a.pin:
        driver.dmrg(build(a.pin), ket, n_sweeps=warm, bond_dims=[D] * warm, noises=noises, thrds=[1e-6] * warm, iprint=0, tol=0); warm = 3; noises = [0] * 3
    driver.dmrg(mpo, ket, n_sweeps=warm, bond_dims=[D] * warm, noises=noises, thrds=[1e-6] * warm, iprint=0, tol=0)
    n = a.max_sweeps; driver.dmrg(mpo, ket, n_sweeps=n, bond_dims=[D] * n, noises=[0] * n, thrds=[1e-8] * n, iprint=0, tol=a.tol)
    bd, dw, es = driver.get_dmrg_results(); es = np.asarray(es).reshape(len(es), -1)[:, 0]
    kc = driver.adjust_mps(driver.copy_mps(ket, tag="EVC"), dot=1)[0]; idm = driver.get_identity_mpo()
    e = driver.expectation(kc, mpo, kc) / driver.expectation(kc, idm, kc)
    ent = driver.get_bipartite_entanglement(kc) if hasattr(driver, "get_bipartite_entanglement") else [float("nan")]
    corr = {}
    if L * L == N:
        for nm, dx, dy in (("x", 1, 0), ("y", 0, 1)):
            q = driver.expr_builder(); m = 0
            for x in range(L - dx):
                for y in range(L - dy): q.add_term("(T+T)0", sorted([pos[x * L + y], pos[(x + dx) * L + y + dy]]), -np.sqrt(3) / 2); m += 1
            corr[nm] = driver.expectation(kc, driver.get_mpo(q.finalize(adjust_order=False), iprint=0), kc) / driver.expectation(kc, idm, kc) / m
    print(json.dumps(dict(order=a.order, pin=a.pin, noise=a.noise, D=D, E_pauli=4 * e, E_per_site=e / N, dw=float(np.max(dw[-1])), sweeps=warm + len(es), last_gain=float(es[-2] - es[-1]) if len(es) > 1 else None,
                          Smax=float(np.max(ent)), ss=corr, t=round(time.time() - t0))), flush=True)
    if D in exports: print("EXPORT", D, *export(ket, D, e), round(time.time() - t0), flush=True)
