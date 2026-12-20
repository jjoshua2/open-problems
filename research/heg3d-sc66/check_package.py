"""Package checks for submission-sc66b20: build params/configs, logpsi parity
vs research kernel, antisymmetry, compression re-screen on packaged state."""
import hashlib, json, math, os, sys
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("XLA_FLAGS", "--xla_cpu_multi_thread_eigen=false")
import numpy as np
import jax
jax.config.update("jax_enable_x64", True)

HERE = os.path.dirname(os.path.abspath(__file__))
PKG = os.path.join(HERE, "submission-sc66b20")
TEST = os.path.join(HERE, "..", "heg3d-sc66-test")
sys.path.insert(0, TEST)
sys.path.insert(0, PKG)
import sc66 as S            # research kernel (own reimplementation)
import state as packaged    # packaged export

d = np.load(os.path.join(TEST, "final_arm2_state.npz"))
theta, c3 = np.array(d["theta"]), np.array(d["c3"])
params = dict(u_par=theta[0:8], u_anti=theta[8:16],
              eta_par=theta[16:24], eta_anti=theta[24:32],
              p=theta[32:36], c3=c3,
              ls=np.array([1, 2, 3, 4]), w_frac=np.array([0.55, 0.75, 0.95]),
              r0_frac=np.float64(0.30))
np.savez(os.path.join(PKG, "params.npz"), **params)
sha = hashlib.sha256(open(os.path.join(PKG, "params.npz"), "rb").read()).hexdigest()

inst = {"model": "HEG3D", "lattice": "sc",
        "params": {"N_up": 33, "N_dn": 33, "rs": 20.0, "twist": "Gamma"}}
apply_fn = packaged.build(inst)
apply_jit = jax.jit(lambda p, x: apply_fn(p, x))

samp = np.load(os.path.join(TEST, "final_sample.npz"))["samp"]  # (24,60,198)
flat = samp.reshape(-1, 198)

# --- logpsi parity vs research kernel on 96 configs ---
x = flat[:96]
sign, logabs = apply_jit(params, x)
sign, logabs = np.asarray(sign), np.asarray(logabs)
ref = np.asarray(S.logabs_batch(theta, c3, x))
parity = float(np.max(np.abs(logabs - ref)))
print(f"parity max|dlog| = {parity:.3e}  signs in {sorted(set(sign.tolist()))}")

# --- antisymmetry: swap two same-spin electrons (0<->1 up, 33<->34 dn) ---
def swapped(x, i, j):
    y = x.reshape(len(x), 66, 3).copy()
    y[:, [i, j]] = y[:, [j, i]]
    return y.reshape(len(x), 198)
anti = {}
for i, j in [(0, 1), (33, 34)]:
    s2, l2 = apply_jit(params, swapped(x[:16], i, j))
    anti[f"{i}<->{j}"] = dict(
        sign_flip=bool(np.all(np.asarray(s2) == -sign[:16])),
        max_dlog=float(np.max(np.abs(np.asarray(l2) - logabs[:16]))))
print("antisymmetry", anti)

# --- configs.npz: 16 reference configs + packaged logpsi ---
cx = flat[::90][:16]
cs, cl = apply_jit(params, cx)
np.savez(os.path.join(PKG, "configs.npz"), x=cx,  # complex logpsi: logabs + i*pi*(sign<0)
         logpsi=(np.asarray(cl) + 1j*np.pi*(np.asarray(cs) < 0)).astype(np.complex128), sign=np.asarray(cs))

# --- compression re-screen on packaged state (research protocol) ---
def logabs_pkg(z):
    outs = []
    for s in range(0, len(z), 48):
        _, la = apply_jit(params, z[s:s + 48])
        outs.append(np.asarray(la))
    return np.concatenate(outs)

x_chains = samp[:12, :8]
n_chains, k, _ = x_chains.shape
flatc = x_chains.reshape(-1, 198)
r = flatc.reshape(-1, 66, 3)
f = r / S.L
f = f - np.floor(f)
rng = np.random.default_rng(5)
maps = []
for cc in (0.98, 0.9, 0.7, 0.5):
    maps.append((f"all x{cc}", (0.5 + cc * (f - 0.5)) * S.L, 66 * 3 * math.log(cc)))
for _ in range(8):
    i, j = rng.choice(66, 2, replace=False)
    for cc in (0.5, 0.1):
        dd = f[:, i] - f[:, j]
        dd = dd - np.round(dd)
        y = r.copy()
        y[:, i] = r[:, j] + cc * (dd * S.L)
        maps.append((f"pair {i}->{j} x{cc}", y, 3 * math.log(cc)))
base = logabs_pkg(flatc)
tests = len(maps) * 3
slack = math.sqrt(math.log(tests / 1e-6) / (2 * n_chains))
cap = math.log(len(maps) * len(flatc)) + 20.0
worst, worst_map, fails = -np.inf, "", []
for name, y, logj in maps:
    B = (2 * (logabs_pkg(y.reshape(len(y), -1)) - base) + logj).reshape(n_chains, k)
    top = float(np.max(B))
    if top > worst:
        worst, worst_map = top, name
    if top > cap:
        fails.append(f"{name}: B={top:.3g} > cap {cap:.3g}")
    for b in (2.0, 5.0, 10.0):
        frac = float(np.mean(np.mean(B >= b, axis=1)))
        if frac > math.exp(-b) + slack:
            fails.append(f"{name}: B>={b} frac {frac:.3f} > {math.exp(-b) + slack:.3f}")
comp = dict(worst_B=float(worst), worst_map=worst_map,
            pass_=len(fails) == 0, fails=fails, cap=float(cap))
print("compression", comp)

out = dict(params_sha256=sha, parity_max_dlog=parity,
           antisymmetry=anti, compression=comp)
json.dump(out, open(os.path.join(PKG, "compression_packaged.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
