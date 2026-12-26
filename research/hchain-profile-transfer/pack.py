"""Archive only a tagged block2 state. Split the assembled archive for transport."""

import argparse
import re
import tarfile
from hashlib import sha256
from pathlib import Path

from archive import names


def pack(folder, tag, n):
    if n not in (70, 102) or not re.fullmatch(r"[A-Z]+[0-9]*", tag):
        raise ValueError("unexpected size or tag")
    files = [item.replace("P200", tag) for item in names("P200", n)]
    path = Path(tag + ".tar.xz")
    with tarfile.open(path, "x:xz", preset=3, format=tarfile.USTAR_FORMAT) as out:
        for name in files:
            member = tarfile.TarInfo(name)
            member.size = (folder / name).stat().st_size
            with (folder / name).open("rb") as f:
                out.addfile(member, f)
    with tarfile.open(path, "r:xz") as inp:
        if inp.getnames() != files:
            raise ValueError("incomplete archive")
        for member in inp:
            if inp.extractfile(member).read() != (folder / member.name).read_bytes():
                raise ValueError(member.name)
    data = path.read_bytes()
    print(sha256(data).hexdigest(), path, sep="  ")
    limit = 9 * 1024**2
    if len(data) > limit:
        for i, start in enumerate(range(0, len(data), limit)):
            part = Path(path.name + f".part{i}")
            buf = data[start : start + limit]
            with part.open("xb") as f:
                f.write(buf)
            print(sha256(buf).hexdigest(), part, sep="  ")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("folder", type=Path)
    p.add_argument("tag")
    p.add_argument("n", type=int)
    a = p.parse_args()
    pack(a.folder, a.tag, a.n)
