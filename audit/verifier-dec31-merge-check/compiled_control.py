"""Check that restarting a compiled 18-electron trajectory keeps its evidence.
Run from the tested verifier checkout with Python -m pytest and this file.
"""
from pathlib import Path
import sys

import jax
import numpy as np

from qrec_verify import continuum as C, heg_kernels as HK, heg_resume, resume
from qrec_verify.heg_bands import BandProbe

sys.path.insert(0, str(Path(C.__file__).resolve().parents[1] / "tests"))
import test_heg_kernels as fixtures


def test_production_and_last_block(tmp_path, monkeypatch):
    jax.config.update("jax_enable_x64", True)
    monkeypatch.setitem(fixtures.FORMS, "pair2d-closed", ("HEG2D", 9, 9, lambda u, d: fixtures.pair2d(u, d, layers=1)))
    inst, st = fixtures.state("pair2d-closed", tmp_path)
    cell = C.cell_from_instance(inst)
    monkeypatch.setattr(heg_resume, "SAVE_EVERY_S", 0.)
    saves = {}

    class Capture(resume.Checkpoint):
        def save(self, vs, values, *args):
            super().save(vs, values, *args)
            if values["b"] > 0:
                saves[values["b"]] = self.path.read_bytes()

    def trajectory(ck):
        k, reason = HK.automatic(inst, st.variables)
        assert k is not None, reason
        probe = BandProbe(cell)
        data = C.collect(st.model, st.variables, cell, seed=23, n_chains=16, block=8, n_burn=100,
                         thin=5, method="revrev", min_samples=256, chunk=16, max_seconds=600,
                         checkpoint=ck, kernel=k, band_probe=probe)
        assert not data.get("incomplete") and data["kernel_check"].report()["pass"]
        assert probe.reason is None and probe.count == 16 and probe.total is not None
        return data, probe

    ident = {"seed":23, "residuals":True}
    full, expected = trajectory(Capture(tmp_path/"whole.json", ident))
    assert sorted(saves) == [1, 2]
    for block, raw in saves.items():
        ck = resume.Checkpoint(tmp_path/f"cut{block}.json", ident)
        ck.path.write_bytes(raw)
        result, actual = trajectory(ck)
        assert ck.resumed_at == [{"burn":100, "blocks":block}]
        for name in ("e_loc", "t_lap", "t_grad", "logabs", "acc", "gate_samples", "compression_samples",
                     "compression_logabs", "compression_e", "compression_t_lap"):
            np.testing.assert_array_equal(full[name], result[name], err_msg=name)
        assert full["kernel_check"].report() == result["kernel_check"].report()
        assert full["repeat_check"] == result["repeat_check"]
        np.testing.assert_array_equal(expected.total, actual.total)
        assert expected.report() == actual.report()
    print("kernel evidence", full["kernel_check"].report())
