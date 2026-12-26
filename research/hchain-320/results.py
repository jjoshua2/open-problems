"""Regenerate the high-budget comparisons from stored-state contractions and ranks."""

import csv
import json
from pathlib import Path

from forecast import model

from transfer import requests

here = Path(__file__).resolve().parent
old = here.with_name("hchain-102-multiplets")
previous = here.with_name("hchain-256")
scale = 1e6 / 102


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def scores(path):
    totals = {}
    for line in path.read_text().splitlines():
        if not line.startswith("STORED "):
            continue
        _, tag, norm, e, per = line.split()
        e = float(e)
        if (
            not abs(e / 102 - float(per)) < 1e-12
            or tag in totals
            or not 0.95 < float(norm) < 1.001
        ):
            raise ValueError(line)
        totals[tag] = (float(norm), e)
    if not totals:
        raise ValueError(path)
    return totals


def write(name, header, rows):
    with (here / name).open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(header.split())
        w.writerows(rows)


def estimates():
    x = next(v for v in read(old / "precursors.csv") if v["pr"] == "395")
    v = {r["tag"]: float(r["total_Ha"]) for r in read(old / "results.csv")}
    for tag, folder in [("256", previous), ("320", here / "logs")]:
        for prefix, log in [("L", "contract"), ("P", "polish")]:
            z, e = scores(folder / (log + ".log"))[prefix + tag]
            if abs(z - 1) > 2e-8:
                raise ValueError(tag)
            v[prefix + tag] = e
        if abs(v["P" + tag] - scores(folder / "reload.log")["P" + tag][1]) > 1e-10:
            raise ValueError("archive")
    p, e = model(x)
    orig = e(256) - e(320)
    recent = (
        scale
        * (v["L200"] - v["L256"])
        * (1 - (256 / 320) ** p)
        / ((256 / 200) ** p - 1)
    )
    obs = scale * (v["L256"] - v["L320"])
    for name, pred in [("original", orig), ("recent", recent), ("zero", 0.0)]:
        print(
            "increment",
            name,
            "forecast",
            round(pred, 6),
            "absolute error",
            round(abs(obs - pred), 6),
        )
    print(
        "observed increment",
        round(obs, 6),
        "one-site gain",
        round(scale * (v["L320"] - v["P320"]), 6),
    )
    out = []
    for tag in ["L200", "P200", "L256", "P256", "L320", "P320"]:
        total = v[tag]
        gains = [
            (base - total) * scale
            for base in [v["P256"], float(x["ref_total"]), float(x["cut_total"])]
        ]
        out.append([tag, total, total / 102, *[f"{t:.6f}" for t in gains]])
    write(
        "energies.csv",
        "tag total_Ha Ha_per_atom gain_vs_P256 gain_vs_K121 gain_vs_old90",
        out,
    )
    return v


def compare(v):
    out = []
    for b, source in [(200, "P256"), (256, "P320"), (320, "P320")]:
        folder = here / f"b{b}"
        pair = scores(folder / "direct.log")
        for name in ["C"] if b == 320 else ["HF", "HA", "C"]:
            pair.update(scores(folder / (name + ".log")))
        names = {"F", "A", "C"} if b == 320 else {"F", "A", "HF", "HA", "C"}
        if set(pair) != {n + str(b) for n in names}:
            raise ValueError(("incomplete", b))
        ref = json.loads((folder / (source + ".json")).read_text())
        req = read(folder / "caps.csv")
        if ref["tag"] != source or [int(r["source_rank"]) for r in req] != ref["ranks"]:
            raise ValueError("source ranks")
        f2, a2 = [sum(int(r[name + str(b)]) ** 2 for r in req) for name in ["F", "A"]]
        if b == 320:
            cap = ref["sum_squares"] * 90 // 100
            common = max(int(r["F320"]) for r in req)
            if (
                max(a2, f2) > cap
                or sum(min(common + 1, x) ** 2 for x in ref["ranks"]) <= cap
            ):
                raise ValueError("hard-ceiling budget")
        elif 100 * a2 > 97 * f2:
            raise ValueError("adaptive budget")
        sol = json.loads((folder / "dp.json").read_text())
        if b == 320:
            actual = json.loads((folder / "F320.json").read_text())["sz_coefficients"]
            if not (
                sol["lower"] <= sol["loss"]
                and sol["cost"] <= sol["limit"] == 99 * actual // 100
            ):
                raise ValueError("flat correction")
        else:
            if not (
                sol["lower"] <= sol["loss"] <= sol["greedy_loss"]
                and sol["cost"] <= sol["greedy_cost"] == sol["limit"]
            ):
                raise ValueError("planning costs")
            print(
                "C" + str(b),
                "proxy reduction %",
                round(100 * (1 - sol["loss"] / sol["greedy_loss"]), 4),
                "dual gap % of proxy",
                round(100 * (1 - sol["lower"] / sol["loss"]), 4),
            )
        for tag, (z, energy) in pair.items():
            record = json.loads((folder / (tag + ".json")).read_text())
            if record["tag"] != tag or not abs(z - record["norm2"]) < 1e-9:
                raise ValueError(tag)
            ranks = record["ranks"]
            if (
                len(ranks) != 101
                or max(ranks) != record["peak"]
                or sum(r * r for r in ranks) != record["sum_squares"]
            ):
                raise ValueError(tag)
            rawtag = tag.removeprefix("H")
            rr = read(folder / "sector_caps.csv") if tag.startswith("C") else req
            ranks_req = [int(r[rawtag]) for r in rr]
            excess = max(x - y for x, y in zip(ranks, ranks_req, strict=True))
            if tag.startswith("H") and excess > 0:
                raise ValueError(("native ceiling", tag, excess))
            control = ("HF" if tag.startswith("H") else "F") + str(b)
            profile = json.loads((folder / (control + ".json")).read_text())
            size = record["sz_coefficients"]
            delta = 100 * (1 - size / profile["sz_coefficients"])
            gain = scale * (pair[control][1] - energy)
            versus = scale * (v["P" + str(b)] - energy)
            out.append(
                [
                    tag,
                    source,
                    energy,
                    energy / 102,
                    max(ranks_req),
                    max(ranks),
                    excess,
                    size,
                    record["tensor_bytes"],
                    f"{(1 - record['fidelity']) * 1e6:.9f}",
                    f"{gain:.6f}",
                    f"{delta:.5f}",
                    f"{versus:.6f}",
                ]
            )
            if b == 320:
                old = v["P256"] - v["P320"]
                print(
                    tag,
                    "saved vs source %",
                    round(100 * (1 - size / ref["sz_coefficients"]), 5),
                    "retained gain %",
                    round(100 * (v["P256"] - energy) / old, 5) if old > 0 else None,
                )
            elif tag.startswith("A"):
                print(tag, "joint criterion", gain > 0 and delta >= 0)
    write(
        "allocation.csv",
        "tag source total_Ha Ha_per_atom requested_peak actual_peak max_excess coeffs tensor_bytes infidelity_ppm gain_vs_flat saving_percent_vs_flat gain_vs_same_budget_P",
        out,
    )


def growth(v):
    folder = here / "transfer"
    source = json.loads((here / "b256/P320.json").read_text())
    if source != json.loads((here / "b320/P320.json").read_text()):
        raise ValueError("profile mismatch")
    scale_milli, expected = requests(source, read(here / "b200/caps.csv"))
    req = read(folder / "transfer.csv")
    if [int(r["G320"]) for r in req] != expected or any(
        int(r["U320"]) != 320 for r in req
    ):
        raise ValueError("transferred plan")
    print("scale", scale_milli / 1000)
    out = []
    for tag in ("P320", "U320", "G320"):
        if tag == "P320":
            profile = source
            z, e = scores(here / "logs/polish.log")[tag]
        else:
            profile = json.loads((folder / (tag + ".json")).read_text())
            z, e = scores(folder / (tag + ".log"))[tag]
        if profile["tag"] != tag or not abs(z - profile["norm2"]) < 1e-9:
            raise ValueError(tag)
        requested = [int(r[tag]) for r in req]
        excess = max(x - y for x, y in zip(profile["ranks"], requested, strict=True))
        if excess > 0:
            raise ValueError(("growth cap", tag, excess))
        out.append(
            [
                tag,
                e,
                e / 102,
                max(requested),
                profile["peak"],
                profile["sum_squares"],
                profile["sz_coefficients"],
                profile["tensor_bytes"],
                profile["fidelity"],
                f"{(v['P320'] - e) * scale:.6f}",
            ]
        )
    if abs(scores(folder / "reloadG.log")["G320"][1] - out[-1][1]) > 1e-10:
        raise ValueError("adaptive archive")
    write(
        "growth.csv",
        "tag total_Ha Ha_per_atom requested_peak actual_peak sum_squares coeffs tensor_bytes fidelity gain_vs_P320",
        out,
    )


def precision(v):
    tighter = scores(here / "logs/precision.log")
    gains = []
    for tag in ["P256", "P320"]:
        z, e = tighter[tag]
        if abs(z - 1) > 2e-8:
            raise ValueError(tag)
        gains.append((v[tag] - e) * scale)
        print(tag, "tighter shift", round(gains[-1], 10))
    print("gain change", gains[1] - gains[0])
    g = (
        scores(here / "transfer/G320.log")["G320"][1]
        - scores(here / "transfer/precisionG.log")["G320"][1]
    ) * scale
    print("adaptive shift and gain change", g, g - gains[1])


if __name__ == "__main__":
    values = estimates()
    compare(values)
    growth(values)
    precision(values)
