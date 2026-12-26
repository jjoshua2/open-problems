"""Save all the binary files of one named block2 MPS without scratch data."""

import hashlib
import re
import sys
import tarfile
from pathlib import Path


def names(tag, n=102):
    if not re.fullmatch(r"[LP][0-9]+", tag):
        raise ValueError(tag)
    yield tag + "-mps_info.bin"
    for i in range(-1, n):
        yield f"F.MPS.{tag}.{i}"
    for side in ("LEFT", "RIGHT"):
        for i in range(n + 1):
            yield f"F.MPS.INFO.{tag}.{side}.{i}"


def pack(folder, tag):
    path = Path(f"{tag}.tar.xz")
    with tarfile.open(path, "w:xz", preset=3, format=tarfile.USTAR_FORMAT) as ar:
        for name in names(tag):
            info = tarfile.TarInfo(name)
            info.size = (folder / name).stat().st_size
            with (folder / name).open("rb") as f:
                ar.addfile(info, f)
    with tarfile.open(path, "r:xz") as ar:
        if ar.getnames() != list(names(tag)):
            raise ValueError("Unexpected member list")
        for member in ar:
            if ar.extractfile(member).read() != (folder / member.name).read_bytes():
                raise ValueError(member.name)
    print(hashlib.sha256(path.read_bytes()).hexdigest(), path, sep="  ")


if __name__ == "__main__":
    pack(Path(sys.argv[1]), sys.argv[2])
