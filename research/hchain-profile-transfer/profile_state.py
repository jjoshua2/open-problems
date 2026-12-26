"""Audit one real block2 checkpoint at a time, always on a temporary copy."""

import argparse
import json
import shutil
import struct
import tempfile
from pathlib import Path

from archive import names
from born import draw
from pyblock2.algebra.io import MPSTools
from pyblock2.driver.core import DMRGDriver, SymmetryTypes
from sector_cost import cost_profile, multiplicities
from spin_check import blocks, check


def inspect(folder, tag, temp, samples=0):
    header = (folder / f"F.MPS.{tag}.-1").read_bytes()
    n, center, dot = struct.unpack_from("<iii", header)
    if n not in (70, 102) or center not in (0, n - 1, n - 2) or dot not in (1, 2):
        raise ValueError((n, center, dot))
    forms = header[12 : 12 + n].decode("ascii")
    if dot == 2:
        if center == 0 and forms == "C" + "R" * (n - 1):
            forms = "K" + forms[1:]
        elif center == n - 2 and forms == "L" * (n - 1) + "C":
            forms = forms[:-1] + "S"
        else:
            raise ValueError("unsupported two-site layout")
    for old in names("P200", n):
        name = old.replace("P200", tag)
        shutil.copyfile(folder / name, temp / name)
    driver = DMRGDriver(
        scratch=str(temp), symm_type=SymmetryTypes.SU2, n_threads=1, stack_mem=96 << 20
    )
    driver.initialize_system(n_sites=n, n_elec=n, spin=0)
    ket = driver.load_mps(tag=tag, nroots=1)
    if (ket.info.target.n, ket.info.target.twos) != (n, 0):
        raise ValueError("target")
    if dot == 2:
        ket = driver.adjust_mps(ket, dot=1)[0]
    if ket.center == n - 1 and ket.canonical_form[-1] == "K":
        ket.flip_fused_form(n - 1, None, driver.prule)
        ket.save_data()
    state = MPSTools.from_block2(driver.mps_change_to_sz(ket, "AUDIT"))
    details = check(state)
    cuts = [{(0, 0): 1}]
    measured = []
    for i, t in enumerate(state.tensors):
        table = blocks(t, i, n)
        dims = {}
        for (q, z, p, s), m in table.items():
            if dims.setdefault((q + p, z + s), m.shape[1]) != m.shape[1]:
                raise ValueError("inconsistent layout")
        cuts.append(multiplicities(dims))
        measured.append(sum(m.size for m in table.values()))
    if cuts[-1] != {(n, 0): 1}:
        raise ValueError("wrong final cut")
    computed = cost_profile(cuts, forms)
    sizes = [(folder / f"F.MPS.{tag}.{i}").stat().st_size for i in range(n)]
    for key, observed in (("sz_coefficients", measured), ("tensor_bytes", sizes)):
        for i, (x, y) in enumerate(zip(observed, computed[key], strict=True)):
            if x != y:
                raise ValueError((tag, key, i, x, y))
    ranks = [sum(c.values()) for c in cuts[1:-1]]
    details.update(
        n=n,
        tag=tag,
        peak=max(ranks),
        sum_squares=sum(x * x for x in ranks),
        ranks=ranks,
    )
    details.update({k: sum(v) for k, v in computed.items()})
    if samples:
        x, _, stats = draw(state, samples, seed=1947)
        details["sampling"] = {"draws": len(x), "seed": 1947, **stats}
    return details


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep spin and sample assertions enabled")
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("tag")
    parser.add_argument("--samples", type=int, default=0)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        print(
            json.dumps(
                inspect(args.folder, args.tag, Path(tmp), args.samples), indent=2
            )
        )
