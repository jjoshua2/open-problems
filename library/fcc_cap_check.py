"""Fixed-position diagnostic of the separate 3D kernels on #543 and #544.

Computes no Monte Carlo estimate. Requires the NumPy wheel's ILP64 OpenBLAS,
g++ and an AVX-512 CPU. Only these reviewed source files can be compiled.
"""
import argparse
import ctypes as ct
import hashlib
import itertools
import json
from pathlib import Path
import subprocess
import sys
import types

import numpy as np

import kinetic_trace
import recheck


PINS = "a9720ea9f0e4b31caaccada0488e0c51f724d5334b275077b48ed68e438dba13"
NAMES = {543: "sjb_lu.cpp", 544: "sjb_lf2.cpp"}


def files(pr, cache):
    path = recheck.check(recheck.Q04.parent / "fcc_inputs.json", PINS)
    pins = json.loads(path.read_text())[str(pr)]
    return {name: recheck.materialize(cache / str(pr), name, url, sha)
            for name, (url, sha) in pins.items()}


def kernel(source, out):
    if "avx512f" not in Path("/proc/cpuinfo").read_text().split():
        raise RuntimeError("This kernel requires AVX-512F")
    libs = list((Path(np.__file__).resolve().parents[1]/"numpy.libs").glob("libscipy_openblas64_*.so*"))
    if len(libs) != 1:
        raise RuntimeError("Expected the ILP64 OpenBLAS in the NumPy wheel")
    obj, so = out/"kernel.o", out/"kernel.so"
    subprocess.run(["g++", "-std=c++17", "-O3", "-march=native", "-ffast-math", "-fopenmp",
                    "-mprefer-vector-width=512", "-fPIC", "-c", str(source), "-o", str(obj)], check=True)
    subprocess.run(["g++", "-shared", "-fopenmp", str(obj), "-o", str(so), str(libs[0]),
                    "-Wl,-rpath,"+str(libs[0].parent), "-lmvec", "-lm"], check=True)
    lib = ct.CDLL(str(so))
    I, D = ct.c_int, ct.c_double
    A = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
    J = np.ctypeslib.ndpointer(np.int32, flags="C_CONTIGUOUS")
    for name, args in dict(setup=[I,I,A,A,I,D,D,I,I,A,J,I,A,I,A,D], setpar=[A]*5, setcap=[D],
                           logs=[I,A,A], measure=[I,A,A,A], grad1=[A,A]).items():
        f = getattr(lib, name)
        f.restype, f.argtypes = (D if name == "grad1" else None), args
    lib.nfeat.restype = I
    return lib, recheck.digest(so)


def setup(lib, cell, p):
    A = cell.A
    B = 2*np.pi*np.linalg.inv(A).T
    side = 2*A[0, 1]
    lc = side/np.sqrt(8.)
    ns = len(p["pc"])
    nu, nd = cell.n_up, cell.n_dn
    shapes = dict(u_same=(9,), u_opp=(9,), eta_same=(8,), eta_opp=(8,),
                  m_up=(nu//2, 3), m_dn=(nd//2, 3), T=(8, 8), ps=(ns,), pc=(ns,), cap=())
    if ((nu, nd) not in ((169, 0), (137, 137)) or ns != 8 or set(p) != set(shapes)
            or any(p[k].shape != shape or not np.isfinite(p[k]).all() for k, shape in shapes.items())
            or float(p["cap"]) != 2.):
        raise ValueError("Unexpected FCC checkpoint")
    half = np.array([m for m in itertools.product(range(-4, 5), repeat=3) if m > (0, 0, 0)])
    vec = half @ B
    norm = np.round((vec*vec).sum(1)/((2*np.pi)**2/cell.volume**(2/3)), 9)
    shell = np.searchsorted(np.unique(norm), norm)
    keep = shell < ns
    G = vec[keep]
    ku, kd = p["m_up"]@B, p["m_dn"]@B
    lib.setup(nu, nd, A, np.linalg.inv(A), 1, side, lc, ns, len(G), G,
              shell[keep].astype(np.int32), len(ku), ku, len(kd), kd, 4.05/lc)
    lib.setcap(float(p["cap"]))
    lib.setpar(np.stack([p["u_same"], p["u_opp"]]), np.stack([p["eta_same"], p["eta_opp"]]),
               p["pc"], p["ps"], p["T"])
    if lib.nfeat() != 2*9 + 2*ns + 36 + 2*8:
        raise ValueError("Wrong parameter count")


def run(pr, cache, out):
    paths = files(pr, cache)
    inst = json.loads(paths["instance.json"].read_text())
    sys.path.insert(0, str(recheck.ROOT))
    import verify
    revision = verify.bundle_revision()
    sys.path.insert(0, str(verify.BUNDLE))
    import jax
    import jax.numpy as jnp
    from qrec_verify import continuum as C
    jax.config.update("jax_enable_x64", True)
    cell = C.cell_from_instance(inst)
    with np.load(paths["params.npz"], allow_pickle=False) as z:
        p = {k: np.array(v, dtype=np.float64, order="C") for k, v in z.items()}
    out.mkdir(exist_ok=False, parents=True)
    lib, binary = kernel(paths[NAMES[pr]], out)
    setup(lib, cell, p)
    # Use the exact reviewed file, without using adjacent code or bytecode.
    source = paths["state.py"].read_bytes()
    if hashlib.sha256(source).hexdigest() != "f57904a45547d6970ca49a37ef92b1808339f8e48b7555dfa1fad9712f490e6d":
        raise ValueError("Unreviewed state")
    mod = types.ModuleType("submitted_state")
    exec(compile(source, "state.py", "exec"), mod.__dict__)
    apply = mod.build(inst)
    params = {k: jnp.asarray(v) for k, v in p.items()}
    seed = 6126300 + pr
    rng = np.random.default_rng(seed)
    points = rng.random((6, cell.n, 3))
    # Four uniform points and two with a cluster of twelve same-spin electrons.
    points[4:, :12] = .45 + .10*points[4:, :12]
    x = (points @ cell.A).reshape(6, -1)
    np.save(out/"positions.npy", x)
    log, control = np.empty(6), np.empty(6)
    measured = np.empty((6,4))
    grads = np.empty_like(x)
    lib.logs(6, x, log)
    lib.measure(6, x, measured, np.empty((6, lib.nfeat())))
    log_grad = np.array([lib.grad1(a, g) for a,g in zip(x, grads)])
    lib.setcap(1e8)
    lib.logs(6, x, control)
    lib.setcap(float(p["cap"]))
    evaluate = jax.jit(apply)
    sign, ref = (np.asarray(v) for v in evaluate(params, jnp.asarray(x)))
    uncapped = dict(params, cap=jnp.asarray(1e8, dtype=jnp.float64))
    control_ref = np.asarray(evaluate(uncapped, jnp.asarray(x))[1])
    if not np.all(abs(sign) == 1):
        raise ValueError("Unexpected node")
    def scalar(point):
        return apply(params, point[None])[1][0]
    grad = jax.jit(jax.grad(scalar))
    g = np.stack([np.asarray(grad(point)) for point in x])
    ke = -.5*(measured[:,1]+measured[:,2])
    log_err = np.max(np.abs(np.stack([log, log_grad, measured[:,3]]) - ref), axis=0)
    grad_err = np.max(abs(grads-g), axis=1)
    print("max log and gradient errors", log_err.max(), grad_err.max(), flush=True)
    # Bound peak derivative memory by tracing a single position at a time.
    chosen = list(range(len(x)))
    reference_ke = [float(kinetic_trace.direct(apply, params, x[j:j+1])[0]) for j in chosen]
    if not all(np.isfinite(a).all() for a in (log_err, grad_err, ke, control, control_ref, reference_ke)):
        raise ValueError("Non-finite comparison")
    passed = bool(log_err.max() <= 1e-7 and np.allclose(grads,g,rtol=1e-7,atol=1e-7)
                  and max(abs(control-control_ref)) <= 1e-7 and np.ptp(control-ref) > 1e-7
                  and np.allclose(ke[chosen],reference_ke,rtol=1e-7,atol=1e-7))
    result = dict(pr=pr, diagnostic_only=True, claim_ready=False, passed=passed, verifier=revision,
                  seed=seed, sources={k: recheck.digest(v) for k,v in paths.items()}, binary=binary,
                  positions_sha256=hashlib.sha256(x.tobytes()).hexdigest(), cap=float(p["cap"]),
                  max_log_errors=log_err.tolist(), max_grad_errors=grad_err.tolist(),
                  reference_logabs=ref.tolist(), cap_1e8_minus_reference=(control-ref).tolist(),
                  control_log_errors=abs(control-control_ref).tolist(),
                  kinetic_indices=chosen, kinetic_total=ke[chosen].tolist(), reference_kinetic_total=reference_ke)
    (out/"diagnostic.json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
    print(pr, passed, max(abs(ke[chosen]-reference_ke)), flush=True)
    if not passed:
        raise SystemExit(1)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pr", type=int, choices=sorted(NAMES))
    parser.add_argument("--dir", type=Path, required=True)
    parser.add_argument("--cache", type=Path, default=Path.home()/".cache"/"qmbl-rechecks")
    a = parser.parse_args()
    run(a.pr, a.cache, a.dir.resolve())
