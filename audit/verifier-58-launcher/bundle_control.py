"""Full CLI interruption control. Pass an isolated index directory and a new work directory."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import time

import numpy as np

WAVE = """import jax.numpy as jnp

def build(instance):
    def apply(params, x):
        delta = x[:, :3] - x[:, 3:]
        return jnp.ones(len(x)), -params['strength'] * jnp.cos(delta * params['q']).sum(axis=1)
    return apply
"""
INSTANCE = dict(instance_id="HEG3D/sc_2_P_1_1_2", model="HEG3D", lattice="sc", n_sites=2, boundary="P",
                params=dict(N_up=1, N_dn=1, rs=2, twist="Gamma"), rows=[])


def no_times(x):
    if isinstance(x, dict):
        return {k: no_times(v) for k, v in x.items() if k not in ("wall_s", "share_of_run")}
    if isinstance(x, list):
        return list(map(no_times, x))
    return x


def run(verifier, work):
    os.umask(0o077)
    work.mkdir(exist_ok=False)
    script = verifier.resolve() / "verify.py"
    os.chdir(work)
    Path("instance.json").write_text(json.dumps(INSTANCE))
    Path("wave.py").write_text(WAVE)
    np.savez("p.npz", strength=np.float64(.62), q=2*np.pi/(2*4*np.pi/3*8)**(1/3))
    env = dict(os.environ, QMBL_HEG_SAVE_EVERY_S="0", JAX_ENABLE_X64="true", OMP_NUM_THREADS="1",
               OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    base = [sys.executable, "-u", str(script), "pair", "--instance-file", "instance.json", "--state",
            "jax:wave.py:build", "--params", "p.npz", "--seeds", "5", "6", "--heg-workers", "1", "--dir"]
    def launch(name):
        with open(name + ".txt", "ab") as log:
            return subprocess.Popen(base + [name], env=env, start_new_session=True, stdout=log, stderr=subprocess.STDOUT)
    def path(name, label):
        return Path(name, label + ".json")
    def first():
        return [hashlib.sha256(Path("cut", f).read_bytes()).hexdigest() for f in ("first.json", "first.log")]
    whole = launch("whole")
    cut = launch("cut")
    try:
        ck = Path("cut/second.json.progress.npz")
        while cut.poll() is None:
            if ck.exists():
                with np.load(ck, allow_pickle=False) as z:
                    state = json.loads(z["head"].item())["scalars"]
                if 0 < state["b"] < 16:
                    os.killpg(cut.pid, signal.SIGKILL)
                    assert cut.wait() == -signal.SIGKILL
                    break
            time.sleep(.025)
        else:
            raise AssertionError("no second-sampler production interruption")
        assert not path("cut", "second").exists()
        with np.load(ck, allow_pickle=False) as z:
            state = json.loads(z["head"].item())["scalars"]
        before = first()
        print("interrupted", state["done"], state["b"], flush=True)
        cut = launch("cut")
        rc = [whole.wait(), cut.wait()]
        assert rc == [0, 0], rc
        assert before == first()
        assert not ck.exists()
        result = dict(first_card_and_log_sha256=before, returncodes=rc)
        for name in ("whole", "cut"):
            assert json.loads(path(name, "summary").read_text())["passed"]
        for label in ("first", "second"):
            a, b = [json.loads(path(d, label).read_text()) for d in ("whole", "cut")]
            assert a.pop("resumed_at") == []
            stops = b.pop("resumed_at")
            assert stops == ([] if label == "first" else [dict(burn=state["done"], blocks=state["b"])])
            assert a["n_samples"] == b["n_samples"] == 65536
            assert no_times(a) == no_times(b), [k for k in set(a)|set(b) if no_times(a.get(k)) != no_times(b.get(k))]
            result[label] = dict(resumed_at=stops, samples=a["n_samples"], status=a["status"],
                                 untimed_sha256=hashlib.sha256(json.dumps(no_times(a),sort_keys=True).encode()).hexdigest())
        assert no_times(json.loads(path("cut","summary").read_text())) == no_times(json.loads(path("whole","summary").read_text()))
        print(json.dumps(result, indent=2))
    finally:
        for proc in (cut, whole):
            if proc.poll() is None:
                os.killpg(proc.pid, signal.SIGTERM)
                proc.wait()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("verifier", type=Path)
    parser.add_argument("work", type=Path)
    args = parser.parse_args()
    run(args.verifier, args.work)
