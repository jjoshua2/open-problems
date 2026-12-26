"""Archive just the normalized RA97 state using its real internal tag."""

import hashlib
import os
import tarfile
from pathlib import Path

from archive import names
from train import d


def save():
    tag = "RA97"
    original = d.load_mps(tag=tag, nroots=1)
    if (original.dot, original.center) != (1, 0):
        raise ValueError(tag)
    # Operate on a private extraction of only the RA97 files.
    original.load_tensor(0)
    original.tensors[0].normalize()
    original.save_tensor(0)
    original.unload_tensor(0)
    original.save_data()
    folder = Path(os.environ["MPSDIR"])
    target = Path(tag + ".tar.xz")
    members = [s.replace("P200", tag) for s in names("P200")]
    with tarfile.open(target, "w:xz", preset=3, format=tarfile.USTAR_FORMAT) as arc:
        for name in members:
            info = tarfile.TarInfo(name)
            info.size = (folder / name).stat().st_size
            with (folder / name).open("rb") as f:
                arc.addfile(info, f)
    with tarfile.open(target, "r:xz") as arc:
        if arc.getnames() != members:
            raise ValueError("bad contents")
        for entry in arc:
            if arc.extractfile(entry).read() != (folder / entry.name).read_bytes():
                raise ValueError(entry.name)
    print(hashlib.sha256(target.read_bytes()).hexdigest(), target, sep="  ")


if __name__ == "__main__":
    save()
