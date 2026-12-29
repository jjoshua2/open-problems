"""Pack the adaptive winner without changing the block2 tag or tensor layout."""

import hashlib
import sys
import tarfile
from pathlib import Path

from archive import names


def pack(folder):
    members = [name.replace("P320", "G320") for name in names("P320")]
    path = Path("G320.tar.xz")
    with tarfile.open(path, "w:xz", preset=3, format=tarfile.USTAR_FORMAT) as out:
        for name in members:
            entry = tarfile.TarInfo(name)
            entry.size = (folder / name).stat().st_size
            with (folder / name).open("rb") as data:
                out.addfile(entry, data)
    with tarfile.open(path, "r:xz") as inp:
        if inp.getnames() != members:
            raise ValueError("missing member")
        for entry in inp:
            if inp.extractfile(entry).read() != (folder / entry.name).read_bytes():
                raise ValueError(entry.name)
    print(hashlib.sha256(path.read_bytes()).hexdigest(), path, sep="  ")


if __name__ == "__main__":
    pack(Path(sys.argv[1]))
