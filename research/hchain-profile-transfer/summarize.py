"""Make comparison tables exclusively from normalized contractions and saved profiles."""

import csv
import json
from pathlib import Path

here = Path(__file__).resolve().parent
prior = here.parent / "hchain-320"


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def write(path, keys, rows):
    with path.open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(keys.split())
        w.writerows(rows)


def stored(path, n):
    data = {}
    for line in path.read_text().splitlines():
        if not line.startswith("STORED "):
            continue
        _, t, z, e, a, *_ = line.split()
        if (
            t in data
            or not abs(float(z) - 1) < 2e-8
            or not abs(float(e) / n - float(a)) < 1e-12
        ):
            raise ValueError((path, line))
        data[t] = float(e)
    if not data:
        raise ValueError(path)
    return data


def layout(folder, tag, n, req=None):
    profile = json.loads((folder / (tag + ".json")).read_text())
    r = profile["ranks"]
    if (
        profile["tag"] != tag
        or profile["n"] != n
        or len(r) != n - 1
        or min(r) < 1
        or max(r) != profile["peak"]
        or sum(k * k for k in r) != profile["sum_squares"]
    ):
        raise ValueError(tag)
    if req is not None and any(x > y for x, y in zip(r, req, strict=True)):
        raise ValueError(("rank excess", tag))
    if (
        not abs(profile["norm_squared"] - 1) < 2e-8
        or not abs(profile["spin_squared"]) < 1e-8
    ):
        raise ValueError(("spin", tag))
    checks = profile["sampling"]
    if (
        checks["draws"] < 1024
        or checks["seed"] != 1947
        or not checks["max_relative_probability_error"] < 1e-9
    ):
        raise ValueError(("draws", tag))
    return profile


def migration(cells=("70", "102", "70-r18")):
    rows = []
    for name in cells:
        n = int(name.split("-")[0])
        spacing = 1.8 if name.endswith("r18") else 1.4
        folder = here / name
        data = stored(folder / "score.log", n)
        if name == "70" and abs(data.pop("ALIGNED") - data["FINAL"]) > 1e-10:
            raise ValueError("alignment")
        source = "START" if spacing == 1.8 else "FINAL"
        if set(data) != {source, "F", "A", "S"}:
            raise ValueError(name)
        if spacing == 1.4:
            reference = stored(
                here.parent / "hchain-transfer-14" / name / "reload.log", n
            )["FINAL"]
            if not abs(data[source] - reference) < 1e-10:
                raise ValueError("source mismatch")
        caps = read(here / str(n) / "caps.csv")
        limit = 97 * sum(int(r["reference"]) ** 2 for r in caps) // 100
        ref = layout(folder, "F", n)
        results = {}
        for tag in (source, "F", "A", "S"):
            req = None if tag == source else [int(r[tag]) for r in caps]
            if tag in ("A", "S") and sum(k * k for k in req) > limit:
                raise ValueError("schedule over budget")
            p = layout(folder, tag, n, req)
            gain = (data["F"] - data[tag]) * 1e6 / n
            saved = (1 - p["sz_coefficients"] / ref["sz_coefficients"]) * 100
            sizes = [p[k] for k in ["peak", "sz_coefficients", "tensor_bytes"]]
            rows.append(
                [
                    n,
                    spacing,
                    tag,
                    data[tag],
                    data[tag] / n,
                    *sizes,
                    f"{gain:.8f}",
                    f"{(data[source] - data[tag]) * 1e6 / n:.8f}",
                    f"{saved:.5f}",
                ]
            )
            results[tag] = (gain, saved)
        print(
            name,
            "F to A/S gains and savings",
            results["A"],
            results["S"],
            "gain ratio",
            results["S"][0] / results["A"][0] if results["A"][0] > 0 else None,
        )
        for path in folder.glob("reload-*.log"):
            for tag, e in stored(path, n).items():
                if not abs(e - data[tag]) < 1e-10:
                    raise ValueError(path)
    return rows


def high():
    folder = here / "one"
    summary = read(prior / "growth.csv")
    old = {r["tag"]: float(r["total_Ha"]) for r in summary}
    records = {
        r["tag"]: (int(r["actual_peak"]), int(r["coeffs"]), int(r["tensor_bytes"]))
        for r in summary
    }
    for tag in ("HG320", "HU320", "S320", "HS320"):
        path = (
            folder / "caps.csv"
            if tag.removeprefix("H") == "S320"
            else prior / "transfer/transfer.csv"
        )
        req = [int(r[tag.removeprefix("H")]) for r in read(path)]
        p = layout(folder, tag, 102, req)
        records[tag] = tuple(p[k] for k in ["peak", "sz_coefficients", "tensor_bytes"])
        old[tag] = stored(folder / (tag + ".log"), 102)[tag]
    for path in folder.glob("reload-*.log"):
        for tag, e in stored(path, 102).items():
            if not abs(e - old[tag]) < 1e-10:
                raise ValueError(path)
    rows = []
    for tag in ("P320", "U320", "G320", "S320", "HU320", "HG320", "HS320"):
        e = old[tag]
        control = "HU320" if tag.startswith("H") else "U320"
        rows.append(
            [
                tag,
                e,
                e / 102,
                *records[tag],
                *[f"{(old[t] - e) * 1e6 / 102:.8f}" for t in ("P320", "G320", "U320")],
                f"{100 * (1 - records[tag][1] / records['P320'][1]):.5f}",
                control if tag != "P320" else "",
                f"{(old[control] - e) * 1e6 / 102:.8f}" if tag != "P320" else "",
            ]
        )
    return rows


def rank_comparisons():
    """Compare realized ranks before the optional one-site optimization."""
    rows = []
    for cell, spacing in (("70", 1.4), ("102", 1.4), ("70-r18", 1.8), ("one", 1.0)):
        if cell == "one":
            n = 102
            files = [
                prior / "transfer/U320.json",
                prior / "transfer/G320.json",
                here / "one/S320.json",
            ]
        else:
            n = int(cell.split("-")[0])
            files = [here / cell / f"{t}.json" for t in "FAS"]
        flat, learned, sine = (json.loads(f.read_text())["ranks"] for f in files)
        diff = [abs(x - y) for x, y in zip(sine, learned, strict=True)]
        more = sum(x > y for x, y in zip(sine, flat, strict=True))
        fewer = sum(x < y for x, y in zip(sine, flat, strict=True))
        ratios = [sum(x**k for x in sine) / sum(x**k for x in flat) for k in (2, 3)]
        rows.append(
            [
                n,
                spacing,
                more,
                fewer,
                n - 1 - more - fewer,
                f"{sum(diff) / (n - 1):.4f}",
                max(diff),
                *[f"{x:.6f}" for x in ratios],
            ]
        )
    return rows


if __name__ == "__main__":
    write(
        here / "ranks.csv",
        "n spacing sine_gt_flat sine_lt_flat sine_eq_flat mean_abs_sine_learned max_abs_sine_learned sine_over_flat_sum_squared sine_over_flat_sum_cubed",
        rank_comparisons(),
    )
    write(
        here / "transfers.csv",
        "n spacing tag total_Ha Ha_per_atom peak projected_coefficients tensor_bytes gain_vs_F gain_vs_source saving_percent_vs_F",
        migration(),
    )
    write(
        here / "one.csv",
        "tag total_Ha Ha_per_atom peak projected_coefficients tensor_bytes gain_vs_P320 gain_vs_G320 gain_vs_U320 saving_percent_vs_P320 matched_flat gain_vs_matched_flat",
        high(),
    )
