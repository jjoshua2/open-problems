"""Reload a private copy, then contract norm and total S^2 independently in Sz."""

import json
import shutil
import sys
import tempfile
from math import comb
from pathlib import Path

import numpy as np
from pyblock2.algebra.io import MPSTools
from pyblock2.driver.core import DMRGDriver, SymmetryTypes


def load_sz(directory, tag, work):
    for f in directory.glob("*." + tag + ".*"):
        shutil.copyfile(f, work / f.name)
    shutil.copyfile(directory / (tag + "-mps_info.bin"), work / (tag + "-mps_info.bin"))
    driver = DMRGDriver(
        scratch=str(work), symm_type=SymmetryTypes.SU2, n_threads=1, stack_mem=96 << 20
    )
    driver.initialize_system(n_sites=102, n_elec=102, spin=0)
    ket = driver.load_mps(tag=tag, nroots=1)
    n = ket.n_sites
    target = ket.info.target
    assert n == 102 and (target.n, target.twos) == (n, 0)
    dim = ket.info.get_max_bond_dimension()
    if ket.dot != 1:
        ket = driver.adjust_mps(ket, dot=1)[0]
    # A forward one-site sweep can end with the physical leg fused left (K).
    # block2 0.5.4 needs it fused right (S) here for Sz expansion.
    if ket.center == n - 1 and ket.canonical_form[-1] == "K":
        ket.flip_fused_form(n - 1, None, driver.prule)
        ket.save_data()
    state = MPSTools.from_block2(driver.mps_change_to_sz(ket, "CHECKSZ"))
    return dim, state


def blocks(tensor, site, n):
    site_blocks = {}
    for b in tensor.blocks:
        label = [(int(x.n), int(x.twos)) for x in b.q_labels]
        mat = np.asarray(b.reduced)
        if site == 0:
            label.insert(0, (0, 0))
            mat = mat[None]
        if site == n - 1:
            label.append((n, 0))
            mat = mat[..., None]
        (N, z), (p, q), right = label
        assert right == (N + p, z + q) and (p, q) in ((0, 0), (1, -1), (1, 1), (2, 0))
        assert (N, z, p, q) not in site_blocks and mat.shape[1] == 1
        assert np.isfinite(mat).all()
        site_blocks[N, z, p, q] = mat[:, 0, :]
    return site_blocks


def add(dst, key, val):
    if key in dst:
        dst[key] += val
    else:
        dst[key] = val


def check(state):
    # Partial contractions of I, S+ and S- S+ on the prefix at each cut.
    n = len(state.tensors)
    norm, plus, square = {(0, 0): np.ones((1, 1))}, {}, {}
    count = {(0, 0): 1}
    max_block = max_cut = noff = zoff = 0
    for i, tensor in enumerate(state.tensors):
        data = blocks(tensor, i, n)
        norms, ups, squares, counts, dims = {}, {}, {}, {}, {}
        for (N, z, p, q), v in data.items():
            left, right = (N, z), (N + p, z + q)
            assert dims.setdefault(left, v.shape[0]) == v.shape[0]
            noff, zoff = max(noff, abs(i - N)), max(zoff, abs(z))
            if left in norm:
                x = v.T @ norm[left] @ v
                add(norms, right, x.copy())
                add(counts, right, count[left])
                if q == -1:
                    add(squares, right, x)
                    u = data.get((N, z, 1, 1))
                    if u is not None:
                        add(ups, right, u.T @ norm[left] @ v)
            if left in square:
                add(squares, right, v.T @ square[left] @ v)
            if left in plus:
                u = data.get((N, z + 2, p, q))
                if u is not None:
                    add(ups, right, u.T @ plus[left] @ v)
                if q == 1:
                    w = data.get((N, z + 2, 1, -1))
                    if w is not None:
                        y = w.T @ plus[left] @ v
                        add(squares, right, y + y.T)
        norm, plus, square, count = norms, ups, squares, counts
        max_block = max(max_block, max(dims.values()))
        max_cut = max(max_cut, sum(dims.values()))
    assert list(norm) == [(n, 0)] and norm[n, 0].shape == (1, 1)
    Z = float(norm[n, 0][0, 0])
    S2 = float(square[n, 0][0, 0] / Z)
    assert abs(Z - 1) < 2e-8 and abs(S2) < 1e-8
    return dict(
        norm_squared=Z,
        spin_squared=S2,
        max_sz_dim=max_cut,
        max_block=max_block,
        max_charge_offset=noff,
        max_twosz=zoff,
        pack_covers_all=(noff <= 7 and zoff <= 10),
        balanced_path_fraction=count[n, 0] / comb(n, n // 2) ** 2,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    tag = sys.argv[2]
    with tempfile.TemporaryDirectory() as temp:
        dim, state = load_sz(Path(sys.argv[1]), tag, Path(temp))
        print(json.dumps(dict(tag=tag, su2_dim=dim, **check(state)), indent=2))
