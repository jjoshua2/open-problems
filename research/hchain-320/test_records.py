"""Cross-check the committed tables and audit records without a DMRG installation."""

import json
from csv import DictReader
from math import comb, isclose
from pathlib import Path

here = Path(__file__).resolve().parent


def record(name):
    return json.loads((here / name).read_text())


def table(path):
    with (here / path).open() as f:
        return list(DictReader(f))


def test_audit():
    n = comb(102, 51) ** 2
    for d in (200, 256, 320, "G"):
        audit = record(f"audit{d}.json")
        assert audit["layout"]["total_strings"] == n
        for key, size in [
            ("born", 512),
            ("hop", 512),
            ("uniform", 2048),
            ("boundaries", 5),
        ]:
            assert audit[key]["rows"] == size
            assert 0 <= audit[key]["negative"] <= audit[key]["nonzero"] <= size
            assert audit[key]["max_relative_error"] < 2e-12
        assert audit["born"]["nonzero"] == 512
    assert (
        record("auditG.json")["layout"]["coefficients"]
        == record("transfer/G320.json")["sz_coefficients"]
    )
    assert record("transfer/spinG.json")["su2_dim"] == 375
    assert record("transfer/drawG.json")["draws"] == 4096
    spin = record("spin320.json")
    assert spin["su2_dim"] == 320 and abs(spin["spin_squared"]) < 1e-12
    assert abs(spin["norm_squared"] - 1) < 1e-12
    draw = record("draw320.json")
    assert draw["draws"] == draw["unique"] == 4096
    assert draw["max_relative_probability_error"] < 1e-12
    counts = [
        int(row.split()[1]) for row in (here / "reach320.txt").read_text().splitlines()
    ]
    packed = record("audit320.json")["layout"]
    assert n == counts[0] and counts[1] == packed["supported_paths"] <= counts[2] <= n
    assert isclose(spin["balanced_path_fraction"], counts[1] / n, abs_tol=1e-14)
    assert packed["coefficients"] == record("b320/P320.json")["sz_coefficients"]


def test_layouts():
    rows = [
        json.loads(row) for row in (here / "sector_cost.jsonl").read_text().splitlines()
    ]
    summary = {row["tag"]: row for row in rows}
    assert len(rows) == len(summary)
    profiles = {}
    for folder in ("b200", "b256", "b320", "transfer"):
        for path in (here / folder).glob("*.json"):
            if path.name in {"dp.json", "spinG.json", "drawG.json"}:
                continue
            profile = json.loads(path.read_text())
            tag = profile["tag"]
            assert path.stem == tag
            assert len(profile["ranks"]) == 101 and min(profile["ranks"]) >= 1
            assert sum(k * k for k in profile["ranks"]) == profile["sum_squares"]
            assert max(profile["ranks"]) == profile["peak"]
            assert summary[tag]["sites_checked"] == 102
            for k in ("peak", "sz_coefficients", "tensor_bytes"):
                assert profile[k] == summary[tag][k]
            profiles[tag] = profile
    assert set(profiles) == set(summary)
    rows = table("allocation.csv") + table("growth.csv")
    assert len(rows) == 16
    assert {row["tag"] for row in rows} | {"P256"} == set(summary)
    for row in rows:
        profile = profiles[row["tag"]]
        assert int(row["coeffs"]) == profile["sz_coefficients"]
        assert int(row["tensor_bytes"]) == profile["tensor_bytes"]
        assert int(row["actual_peak"]) == profile["peak"]
        assert abs(float(row["total_Ha"]) / 102 - float(row["Ha_per_atom"])) < 1e-13


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    test_audit()
    test_layouts()
    print("Audit counts, profiles, site costs and tables agree")
