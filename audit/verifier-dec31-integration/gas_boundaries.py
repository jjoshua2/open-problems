"""Short deterministic trajectory checks. From the reviewed verifier checkout run
python -m pytest "$INDEX/audit/verifier-dec31-integration/gas_boundaries.py".
No score, estimate, or raw walker data is written to the index.
"""
import tempfile
from pathlib import Path

import jax
import numpy as np
import pytest

from qrec_verify import continuum as C, heg_resume, resume
from qrec_verify.heg_bands import BandProbe


class Interrupted(Exception):
    pass


@pytest.mark.parametrize("dim,moves,method", [(2, "all", "revrev"), (3, "one", "fdpsi")])
def test_many_stops(dim, moves, method, monkeypatch):
    jax.config.update("jax_enable_x64", True)
    cell = C.make_cell(dim, "square" if dim == 2 else "sc", 2 * dim + 1, 0, 5.)
    model = C.slater_model(cell)
    opts = dict(seed=17, n_chains=4, n_burn=100, block=4, thin=4, min_samples=32, moves=moves,
                method=method, max_seconds=600, refresh_burnin=True, chunk=16, log=lambda *_: None)
    def collect(ck):
        probe = BandProbe(cell)
        result = C.collect(model, {}, cell, checkpoint=ck, band_probe=probe, **opts)
        return result, probe
    control, before = collect(None)
    monkeypatch.setattr(heg_resume, "SAVE_EVERY_S", 0.)
    with tempfile.TemporaryDirectory() as td:
        out = Path(td) / "check.json"
        class StopAt(resume.Checkpoint):
            def save(self, vs, scalars, *args):
                super().save(vs, scalars, *args)
                if self.boundary == (scalars["done"], scalars["burned"], scalars["b"]):
                    raise Interrupted
        for stop in [(50, False, 0), (100, True, 0), (100, True, 1), (100, True, 2)]:
            ck = StopAt(out, {"seed": opts["seed"]})
            ck.boundary = stop
            with pytest.raises(Interrupted):
                collect(ck)
        ck = resume.Checkpoint(out, {"seed": opts["seed"]})
        saved = ck.path.read_bytes()
        with pytest.raises(resume.CannotContinue):
            resume.Checkpoint(out, {"seed": 19})._read()
        assert ck.path.read_bytes() == saved
        after, probe = collect(ck)
        assert ck.resumed_at == [dict(burn=a, blocks=b) for a, b in [(50, 0), (100, 0), (100, 1), (100, 2)]]
        for key in ("e_loc", "t_lap", "t_grad", "logabs", "acc", "compression_samples", "gate_samples",
                    "compression_t_lap", "compression_e", "compression_logabs"):
            np.testing.assert_array_equal(control[key], after[key], err_msg=key)
        for key in ("stop", "step", "repeat_check", "n_burn", "burnin_refresh_accepted", "burnin_refresh_attempted"):
            assert control[key] == after[key], key
        assert before.count == probe.count == 8
        assert probe.reason is None and probe.total is not None
        np.testing.assert_array_equal(before.total, probe.total)
    jax.clear_caches()
