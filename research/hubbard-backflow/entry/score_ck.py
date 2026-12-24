"""op_verify.py with (1) the one-line burn-in fix of NetKet 3.23.0 for NetKet 3.22.4 (2) a restart file for fermion and spin `score` runs, so that a killed machine costs minutes,
and (3) no rounding of configurations that are integers already: np.rint turns int8 into float16, which costs more time than the state itself and changes nothing.
usage: SCORE_CKPT=file python score_ck.py <verifier checkout> score --instance-file ...    (the arguments of op_verify.py)
The restart file holds the chains with their random keys, the verifier's own generator and everything recorded so far. Sampling, checks and statistics are the verifier's code, unchanged."""
import inspect, os, pickle, sys, textwrap, time
import netket.vqs.mc.mc_state.state as S
src = textwrap.dedent(inspect.getsource(S.MCState.sample)); old = "if self.n_discard_per_chain > 0:"
if old in src:
    exec(compile(src.replace(old, "if n_discard_per_chain > 0:"), "MCState.sample (patched)", "exec"), S.__dict__); S.MCState.sample = S.__dict__.pop("sample"); print("[burn-in fix applied to MCState.sample]", flush=True)
v = sys.argv.pop(1); sys.path.insert(0, v)
import jax, numpy as np
import op_verify
from qrec_verify import score as SC
PATH = os.environ.get("SCORE_CKPT"); EVERY = float(os.environ.get("SCORE_CKPT_S", 240)); last = [0.0]
KEYS = ("e_b", "l_b", "a_b", "prev_last", "checks", "rep_x", "rep_l", "rep_n", "rep_worst", "b", "seed", "min_samples")
def pack(x): return (str(x.dtype), np.asarray(jax.random.key_data(x))) if jax.dtypes.issubdtype(x.dtype, jax.dtypes.prng_key) else np.asarray(x)
def unpack(x, like): return jax.random.wrap_key_data(x[1], impl=jax.random.key_impl(like)) if isinstance(x, tuple) else jax.numpy.asarray(x)
def _ck_save(vs, rng, t0, **k):
    if not PATH or time.time() - last[0] < EVERY: return
    last[0] = time.time(); d = dict(k, rng=rng.bit_generator.state, wall=time.perf_counter() - t0, chains=[pack(x) for x in jax.tree_util.tree_leaves(vs.sampler_state)])
    with open(PATH + ".tmp", "wb") as f: pickle.dump(d, f)
    os.replace(PATH + ".tmp", PATH)
def _ck_load(vs, rng, seed, min_samples):
    if not PATH or not os.path.exists(PATH): return None
    d = pickle.load(open(PATH, "rb")); assert (d["seed"], d["min_samples"]) == (seed, min_samples), "restart file of another run"
    leaves, tree = jax.tree_util.tree_flatten(vs.sampler_state); vs.sampler_state = jax.tree_util.tree_unflatten(tree, [unpack(x, l) for x, l in zip(d["chains"], leaves, strict=True)])
    rng.bit_generator.state = d["rng"]; last[0] = time.time(); print(f"[restarted after {d['b']} blocks, {d['wall'] / 60:.1f} min]", flush=True); return d
from qrec_verify import external as EX
_call = textwrap.dedent(inspect.getsource(EX.HostLogPsi.__call__)); _old = "np.rint(x.reshape(-1, self.n_dof)).astype(np.int8)"; assert _call.count(_old) == 1
EX._int8 = lambda a: a.astype(np.int8) if a.dtype.kind in "iub" else np.rint(a).astype(np.int8)
exec(compile(_call.replace(_old, "_int8(x.reshape(-1, self.n_dof))"), "HostLogPsi.__call__ (patched)", "exec"), EX.__dict__); EX.HostLogPsi.__call__ = EX.__dict__.pop("__call__")
src = inspect.getsource(SC.collect_adaptive); names = KEYS[:-2]
def sub(a, b):
    global src; assert src.count(a) == 1, a; src = src.replace(a, b)
sub("    done = 0\n", "    done = 0\n    _r = _ck_load(vs, rng, seed, min_samples)\n    if _r is not None:\n        done = n_burn; t0 -= _r['wall']\n        " + ", ".join(names) + " = " + ", ".join(f"_r['{n}']" for n in names) + "\n")
sub("        tb = time.perf_counter()\n", "        tb = time.perf_counter()\n        _ck_save(vs, rng, t0, " + ", ".join(f"{n}={n}" for n in KEYS) + ")\n")
SC._ck_save, SC._ck_load = _ck_save, _ck_load
exec(compile(src, "collect_adaptive (with restart file)", "exec"), SC.__dict__)
sys.exit(op_verify.main(sys.argv[1:]))
