"""Fixed-path checkpoint test. No production draws or energy estimates.
Run with the verifier on PYTHONPATH and the frozen #634 entry as argv[1].
"""
import hashlib
import json
import os
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from time import perf_counter

import jax
import netket as nk
import numpy as np

from qrec_verify import external, guided, hamiltonians, research, resume, score, spin_resume

jax.config.update("jax_enable_x64", True)
SEED = 96341863  # PR 19's diagnostic, separate from both members of the frozen pair


def fingerprint(obj):
    return {k: hashlib.sha256(getattr(obj, k).tobytes()).hexdigest()
            for k in ("x", "lp", "beta", "moved", "changes")}


def compare(a, b):
    assert fingerprint(a) == fingerprint(b) and a.report == b.report
    assert a.rng.bit_generator.state == b.rng.bit_generator.state
    assert a.probes.bit_generator.state == b.probes.bit_generator.state
    for x, y in zip(resume._leaves(a.vs.sampler_state)[0], resume._leaves(b.vs.sampler_state)[0], strict=True):
        assert (x.dtype, x.shape, x.tobytes()) == (y.dtype, y.shape, y.tobytes())


def replay(entry, folder):
    names = ["instance.json", "square.so", "square.dat", "state.npz"]
    hashes = {name: research.file_digest(entry / name) for name in names}
    inst = json.loads((entry / "instance.json").read_text())
    system = hamiltonians.build(inst)
    guide = entry / "state.npz"
    identity = dict(seed=SEED, hashes=hashes, runtime=resume.runtime(), verifier=research.source_digest())
    ck = resume.Checkpoint(folder / "diagnostic", identity)
    def host():
        return external.load_state("c:" + str(entry / "square.so"), str(entry / "square.dat"), inst, chunk=8192)
    def state(st):
        return nk.vqs.MCState(score.spin_sampler(system), model=st.model, variables=st.variables,
                              sampler_seed=SEED, n_samples=256*16, n_discard_per_chain=0)

    st = host()
    try:
        base = guided.GuidedBurn(state(st), guide, SEED)
        assert base.beta.shape == (256, 16) and base.x.shape == (4096, 196)
        for i in range(4):
            base.step()
            print("control", i+1, file=sys.stderr, flush=True)
        base._sync()
        before = fingerprint(base)
        scalars, arrays = dict(done=4, b=0), {}
        spin_resume.capture(scalars, arrays, base, None, None)
        t = perf_counter()
        ck.save(base.vs, scalars, arrays, {})
        elapsed = perf_counter() - t
        assert ck.failed is None
        size = ck.path.stat().st_size
        boundary = dict(base.report)
        # Preserve the uninterrupted fifth sweep without running two hosts at once.
        base.advance(1)
        print("control", 5, file=sys.stderr, flush=True)
    finally:
        st.close()
    again = host()
    try:
        vs = state(again)
        ladder = np.sort(np.asarray(vs.sampler_state.beta), axis=1)
        def validate(s, a):
            nonlocal restored
            restored, prod = spin_resume.restore(s, a, vs, guide, SEED, 4096, True, None, 196, 16, ladder)
            assert prod is None
        restored = None
        start = perf_counter()
        ck.load(vs, {}, validate)
        restore_time = perf_counter() - start
        assert before == fingerprint(restored) and boundary == restored.report
        restored.advance(1)
        compare(base, restored)
        return dict(identity=identity, versions=research.versions(), host=again.info, chains=256, replicas=16,
                    threads=os.getenv("OMP_NUM_THREADS"), saved_bytes=size, save_s=elapsed, reload_s=restore_time,
                    resumed_at=ck.resumed_at, guide_engine=restored.engine.sha256,
                    sweep_4=boundary, sweep_5=restored.report, hashes_4=before, hashes_5=fingerprint(restored),
                    sampler_leaves_and_random_streams_identical=True, production_draws=0)
    finally:
        again.close()


if __name__ == "__main__":
    with TemporaryDirectory(dir=".") as d:
        print(json.dumps(replay(Path(sys.argv[1]).resolve(), Path(d)), indent=2, allow_nan=False))
