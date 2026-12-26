"""Check that the published tables, controls and archive digests are reproducible."""

import csv
import hashlib
import json
from pathlib import Path

from summarize import high, migration, stored

here = Path(__file__).resolve().parent


def check_hashes(directory, manifest):
    hashes = {}
    for row in (directory / manifest).read_text().splitlines():
        h, name = row.split("  ")
        if Path(name).name != name or name in hashes:
            raise ValueError("bad manifest")
        hashes[name] = h
    full = next(iter(hashes))
    data = hashlib.sha256()
    parts = list(hashes)[1:]
    for p in parts or [full]:
        payload = (directory / p).read_bytes()
        assert hashlib.sha256(payload).hexdigest() == hashes[p]
        data.update(payload)
    assert data.hexdigest() == hashes[full]


def test_hashes():
    for name, tag in [("70", "S"), ("102", "S"), ("70-r18", "A"), ("one", "HG320")]:
        assert (here / name / f"{tag}.sha256").is_file()
        reload = here / name / f"reload-{tag}.log"
        assert set(stored(reload, 70 if name.startswith("70") else 102)) == {tag}
    for manifest in here.glob("*/*.sha256"):
        check_hashes(manifest.parent, manifest.name)


def test_transfers():
    rows = migration()
    with (here / "transfers.csv").open() as f:
        assert list(csv.reader(f))[1:] == [list(map(str, r)) for r in rows]
    for i in range(0, 12, 4):
        source, flat, a, s = rows[i : i + 4]
        assert flat[2] == "F" and flat[5] == 200
        for arm in (a, s):
            assert arm[3] < flat[3] and arm[3] < source[3]
            assert arm[6] < flat[6] and arm[7] < flat[7]
            assert arm[5] > flat[5]
            assert float(arm[-3]) > 0 and float(arm[-1]) > 0


def test_high():
    rows = high()
    with (here / "one.csv").open() as f:
        assert list(csv.reader(f))[1:] == [list(map(str, r)) for r in rows]
    data = {row[0]: row for row in rows}
    assert data["P320"][1] < data["HU320"][1] < data["U320"][1]
    assert data["HG320"][1] < data["G320"][1] < data["P320"][1]
    for start, end in [("U320", "HU320"), ("G320", "HG320")]:
        assert data[start][3:5] == data[end][3:5]
    folder = here / "one"
    audit = json.loads((folder / "audit-HG320.json").read_text())
    profile = json.loads((folder / "HG320.json").read_text())
    assert audit["layout"]["coefficients"] == profile["sz_coefficients"]
    assert audit["layout"]["width"] == profile["max_block"]
    for k, n in [("born", 512), ("hop", 512), ("uniform", 2048), ("boundaries", 5)]:
        assert audit[k]["rows"] == n
        assert audit[k]["max_relative_error"] < 1e-10
    assert audit["born"]["nonzero"] == audit["hop"]["nonzero"] == 512


def test_cutoffs():
    p = here.parent / "hchain-320/transfer"
    old = stored(p / "G320.log", 102)["G320"]
    old_tight = stored(p / "precisionG.log", 102)["G320"]
    new = stored(here / "one/HG320.log", 102)["HG320"]
    new_tight = stored(here / "one/precision-HG320.log", 102)["HG320"]
    change = ((old_tight - new_tight) - (old - new)) * 1e6 / 102
    print("HG320 gain shift", change)
    assert abs(change) < 1e-7
    for fn in ("score.log", "repeat.log"):
        r = stored(here / "70-r18" / fn, 70)
        assert max(r["A"], r["S"]) < r["F"]
        assert abs(r["A"] - r["S"]) * 1e6 / 70 < 1e-5
        print(
            fn,
            "A vs F",
            (r["F"] - r["A"]) * 1e6 / 70,
            "S vs F",
            (r["F"] - r["S"]) * 1e6 / 70,
            "A vs S",
            (r["S"] - r["A"]) * 1e6 / 70,
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    test_hashes()
    test_transfers()
    test_high()
    test_cutoffs()
    print("Checks passed")
