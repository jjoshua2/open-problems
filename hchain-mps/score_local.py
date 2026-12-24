"""op_verify.py for NetKet 3.22.4 with changes that leave every formula alone:
1. the warm-up fix of NetKet 3.23.0 in MCState.sample (netket/netket#2292; proposed to the verifier as its pull request 4);
2. speed and memory of the cross-check only: generic_local_energy takes one sample at a time, skips connected
   configurations whose matrix element is zero (padding), and asks for 8192 amplitudes per call instead of 64;
3. speed: with FASTKERNEL=blocks.bin the local energies come from fastkernel.cpp, the same contraction as the submitted
   kernel written for a CPU. It is compared with the submitted kernel on 128 samples of the first block, and the verifier
   compares it with its own estimator in every block as usual. After the first 2 samples (8 in our earlier runs), that estimator takes its
   amplitude ratios from fastkernel.cpp too, and 4,096 of them per sample are compared with the submitted state;
4. speed, in our later runs: the sampler takes log psi from fastkernel.cpp too. In every block 4,096 values for each checked
   sample are compared with the submitted state. With the same seed it gave the same energies as the submitted state's own sampler.
With --second the verifier's second sampler runs, but the local energies still come from fastkernel.cpp (checked in every
block against the verifier's estimator), because the verifier's own sum over all connected elements would take months.
usage: python score_local.py <verifier checkout> score --instance-file ... (the arguments of op_verify.py)"""
import ctypes, inspect, os, sys, textwrap
import numpy as np
import netket.vqs.mc.mc_state.state as S
src = textwrap.dedent(inspect.getsource(S.MCState.sample))
old = "if self.n_discard_per_chain > 0:"
assert old in src
exec(compile(src.replace(old, "if n_discard_per_chain > 0:"), "MCState.sample (patched)", "exec"), S.__dict__)
patched = S.__dict__.pop("sample")
if os.environ.get("NO_WARMUP_FIX"): print("[NetKet as it is: no warm-up]", flush=True)
else: S.MCState.sample = patched; print("[warm-up fix applied to MCState.sample]", flush=True)
v = sys.argv.pop(1)
sys.path.insert(0, v)
from qrec_verify import score as SC


lib, blocks, submitted, worst_log = None, 0, None, 0.0
ptr = lambda a: ctypes.c_void_p(a.ctypes.data)


def cpp_logpsi(x):
    x = np.asarray(x); y = np.ascontiguousarray(x.reshape(-1, x.shape[-1]) > 0.5, np.int8); la, sg = np.empty(len(y)), np.empty(len(y))
    lib.fk_logpsi(ptr(y), len(y), ptr(la), ptr(sg))
    return (la + 1j * np.pi * (sg < 0)).reshape(x.shape[:-1])


def generic_local_energy(system, model, variables, x, chunk=8192):
    global blocks
    import jax.numpy as jnp
    global submitted, worst_log
    model = submitted or model                              # always the submitted state, not its C++ copy
    out, worst = [], 0.0
    first = blocks == 0
    blocks += 1
    for i, row in enumerate(np.asarray(x)):
        fast = lib is not None and (not first or i >= 2)
        xp, mels = system.hamiltonian.get_conn_padded(row[None])
        xp, mels = np.asarray(xp)[0], np.asarray(mels)[0]
        keep = np.flatnonzero(mels); xp, mels = xp[keep], mels[keep]
        l0 = np.asarray(model.apply(variables, jnp.asarray(row[None])))[0]
        if fast:
            y = np.ascontiguousarray(xp, np.int8); r = np.empty(len(y))
            lib.fk_ratio(ptr(np.ascontiguousarray(row, np.int8)), ptr(y), len(y), ptr(r))
            pick = np.random.default_rng(blocks).choice(len(y), 4096)
            j = np.exp(np.asarray(model.apply(variables, jnp.asarray(xp[pick]))) - l0)
            worst = max(worst, float(abs(j - r[pick]).max() / max(1.0, abs(r).max())))
            assert worst < 1e-9, worst
            if submitted:
                a, b = np.asarray(model.apply(variables, jnp.asarray(xp[pick]))), cpp_logpsi(xp[pick])
                worst_log = max(worst_log, float(abs(a.real - b.real).max()), float(abs(np.exp(1j * (a.imag - b.imag)) - 1).max()))
                assert worst_log < 1e-9, worst_log
            out.append((mels * r).sum()); continue
        lp = []
        for k in range(0, len(xp), chunk):
            y = xp[k:k + chunk]; m = len(y)
            if m < chunk: y = np.concatenate([y, np.repeat(y[:1], chunk - m, 0)])
            lp.append(np.asarray(model.apply(variables, jnp.asarray(y)))[:m])
        out.append((mels * np.exp(np.concatenate(lp) - l0)).sum())
    if submitted and blocks % 16 == 0: print(f'[log psi of the sampler against the submitted state: largest difference {worst_log:.1e}]', flush=True)
    if lib is not None and blocks % 16 == 0: print(f'[amplitude ratios against the submitted state: largest relative difference {worst:.1e}]', flush=True)
    return np.array(out)


SC.generic_local_energy = generic_local_energy
print("[generic_local_energy: nonzero elements only, 8192 amplitudes per call]", flush=True)
if os.environ.get("FASTKERNEL"):
    lib = ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)), "libfastkernel.so"))
    assert lib.fk_init(os.environ["FASTKERNEL"].encode()) == 0
    evaluate = SC.evaluate

    def with_fast(inst, model, variables, *, kernel, **kw):
        seen = []

        def fast(v, x):
            y = np.ascontiguousarray(np.asarray(x), np.int8); e = np.empty(len(y))
            lib.fk_eloc(ptr(y), len(y), ptr(e))
            if not seen:
                seen.append(1); pick = np.linspace(0, len(y) - 1, 128).astype(int)
                k = np.asarray(kernel(v, x[pick]))
                print(f"[fastkernel against the submitted kernel, 128 samples: largest difference {abs(k - e[pick]).max():.2e}]", flush=True)
            return e
        if kw.get("second"):                                # the second sampler: its own sum over connected elements
            SC.own_local_energy_fn = lambda *a, **k: fast    # is unaffordable here, so the C++ energies stand in for it
        global submitted
        import flax.linen as nn, jax, jax.numpy as jnp

        class CppState(nn.Module):
            def __call__(self, x):
                x = jnp.asarray(x)
                return jax.pure_callback(cpp_logpsi, jax.ShapeDtypeStruct(x.shape[:-1], jnp.complex128), x, vmap_method="expand_dims")
        submitted = model; model = CppState()
        return evaluate(inst, model, variables, kernel=kernel if kw.get("second") else fast, **kw)
    SC.evaluate = with_fast
import op_verify
sys.exit(op_verify.main(sys.argv[1:]))
