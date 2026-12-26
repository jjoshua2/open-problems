"""Normalize a private copy, check total spin in Sz, and archive all block2 files."""

import hashlib
import json
import shutil
import tarfile
import tempfile
from pathlib import Path

from archive import names
from pyblock2.algebra.io import MPSTools
from pyblock2.driver.core import DMRGDriver, SymmetryTypes
from spin_check import check


def prepare(n, tag, directory):
    members = [x.replace("P200", tag) for x in names("P200", n)]
    for name in members:
        shutil.copyfile(Path("run/tmp") / name, directory / name)
    driver = DMRGDriver(
        scratch=str(directory),
        symm_type=SymmetryTypes.SU2,
        n_threads=1,
        stack_mem=96 << 20,
    )
    driver.initialize_system(n_sites=n, n_elec=n, spin=0)
    ket = driver.load_mps(tag=tag, nroots=1)
    if (ket.n_sites, ket.info.target.n, ket.info.target.twos, ket.dot) != (n, n, 0, 1):
        raise ValueError("Expected one-site singlet")
    dim = ket.info.get_max_bond_dimension()
    if dim > 200:
        raise ValueError(dim)
    if ket.center == n - 1 and ket.canonical_form[-1] == "K":
        ket.flip_fused_form(n - 1, None, driver.prule)
        ket.save_data()
    projected = MPSTools.from_block2(driver.mps_change_to_sz(ket, "CHECKSZ"))
    record = dict(n=n, tag=tag, su2_dim=dim, **check(projected))
    print(json.dumps(record, indent=2))
    dest = Path("FINAL.tar.xz")
    with tarfile.open(dest, "w:xz", preset=3, format=tarfile.USTAR_FORMAT) as archive:
        for name in members:
            info = tarfile.TarInfo(name)
            info.size = (directory / name).stat().st_size
            with (directory / name).open("rb") as src:
                archive.addfile(info, src)
    with tarfile.open(dest, "r:xz") as archive:
        if archive.getnames() != members:
            raise ValueError("unexpected members")
        for f in archive:
            if archive.extractfile(f).read() != (directory / f.name).read_bytes():
                raise ValueError(f.name)
    Path("SHA256SUMS").write_text(
        hashlib.sha256(dest.read_bytes()).hexdigest() + "  FINAL.tar.xz\n"
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    n = json.loads(Path("instance.json").read_text())["n_sites"]
    if n not in [70, 102]:
        raise ValueError(n)
    with tempfile.TemporaryDirectory() as tmp:
        prepare(n, "FINAL", Path(tmp))
