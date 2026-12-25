"""score_burnin.py that also continues after an interruption: the sampler state, the checker's random generator and all series are saved after the burn-in and after each block (file named by QMBL_CKPT). The arithmetic of the verifier is unchanged.
usage: QMBL_CKPT=file python score_resume.py <verifier checkout> score ..."""
import inspect, os, pickle, sys, textwrap, time, numpy as np, jax, netket.vqs.mc.mc_state.state as S
src = textwrap.dedent(inspect.getsource(S.MCState.sample)); old = "if self.n_discard_per_chain > 0:"
if old in src: exec(compile(src.replace(old, "if n_discard_per_chain > 0:"), "MCState.sample (patched)", "exec"), S.__dict__); S.MCState.sample = S.__dict__.pop("sample"); print("[burn-in fix applied to MCState.sample]", flush=True)
sys.path.insert(0, sys.argv.pop(1)); import op_verify, qrec_verify.score as Q
from qrec_verify import external as EX   # integer configurations need no rounding: np.rint takes int8 through float16, slow and without effect (from the U = 12 thread's score_ck.py)
_call = textwrap.dedent(inspect.getsource(EX.HostLogPsi.__call__)); _old = "np.rint(x.reshape(-1, self.n_dof)).astype(np.int8)"; assert _call.count(_old) == 1
EX._int8 = lambda a: a.astype(np.int8) if a.dtype.kind in "iub" else np.rint(a).astype(np.int8)
exec(compile(_call.replace(_old, "_int8(x.reshape(-1, self.n_dof))"), "HostLogPsi.__call__ (patched)", "exec"), EX.__dict__); EX.HostLogPsi.__call__ = EX.__dict__.pop("__call__")
CK = os.environ["QMBL_CKPT"]; KEYS = ("e_b", "l_b", "a_b", "prev_last", "checks", "rep_x", "rep_l", "rep_n", "rep_worst", "b", "done")
typed = lambda a: isinstance(a, jax.Array) and jax.dtypes.issubdtype(a.dtype, jax.dtypes.prng_key)
def ck_save(vs, v, rng, wall):
    leaves = [(True, np.asarray(jax.random.key_data(a))) if typed(a) else (False, np.asarray(a)) for a in jax.tree_util.tree_leaves(vs.sampler_state)]
    with open(CK + ".tmp", "wb") as f: pickle.dump(dict(v={k: v[k] for k in KEYS}, rng=rng.bit_generator.state, leaves=leaves, wall=wall), f)
    os.replace(CK + ".tmp", CK)
def ck_load(vs, rng):
    if not os.path.exists(CK): return None
    d = pickle.load(open(CK, "rb")); vs.sample(chain_length=1); l, tree = jax.tree_util.tree_flatten(vs.sampler_state); assert len(l) == len(d["leaves"]) and all(np.shape(jax.random.key_data(a) if typed(a) else a) == b.shape for a, (_, b) in zip(l, d["leaves"]))
    vs.sampler_state = jax.tree_util.tree_unflatten(tree, [jax.random.wrap_key_data(b) if t else jax.numpy.asarray(b) for t, b in d["leaves"]]); vs.reset(); rng.bit_generator.state = d["rng"]; print(f"[continued at block {d['v']['b']}, {d['wall'] / 60:.1f} min so far]", flush=True); return d
s = inspect.getsource(Q.collect_adaptive)
def rep(a, b): 
    global s
    assert s.count(a) == 1, a; s = s.replace(a, b)
rep("    done = 0\n    while done < n_burn:", "    done = 0\n    d_ = ck_load(vs, rng)\n    if d_ is not None:\n        v_ = d_['v']; e_b, l_b, a_b, prev_last, checks, rep_x, rep_l, rep_n, rep_worst, b, done = (v_[k] for k in KEYS); t0 -= d_['wall']\n    while done < n_burn:")
rep("    while stop is None or b < MIN_BLOCKS:", "    if d_ is None:\n        ck_save(vs, locals(), rng, time.perf_counter() - t0)\n    while stop is None or b < MIN_BLOCKS:")
rep("        b += 1\n", "        b += 1\n        ck_save(vs, locals(), rng, time.perf_counter() - t0)\n")
Q.__dict__.update(ck_save=ck_save, ck_load=ck_load, KEYS=KEYS); exec(compile(s, "collect_adaptive (resumable)", "exec"), Q.__dict__); sys.exit(op_verify.main(sys.argv[1:]))
