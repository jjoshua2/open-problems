"""Compare stored-state gains to the frozen forecasts. All gains in µHa/atom."""

import csv
import math
from pathlib import Path

from forecast import model

root = Path(__file__).resolve().parent
previous = root.with_name("hchain-102-multiplets")


def read_csv(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def stored(path):
    totals = {}
    for row in path.read_text().splitlines():
        if not row.startswith("STORED "):
            continue
        _, tag, norm, energy, per_atom, _ = row.split()
        if tag in totals or not abs(float(norm) - 1) < 2e-8:
            raise ValueError(row)
        total = float(energy)
        if (
            not math.isfinite(total)
            or not abs(total / int(path.parent.name) - float(per_atom)) < 1e-12
        ):
            raise ValueError(row)
        totals[tag] = total
    return totals


def write(filename, header, rows):
    with (root / filename).open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(header.split())
        w.writerows(rows)


def update(case, source, v):
    p, excess = model(source)
    actual = v[200] - v[160]
    local = (v[160] - v[121]) * (1 - (160 / 200) ** p) / ((160 / 121) ** p - 1)
    original = excess(160) - excess(200)
    return [
        case,
        *(
            f"{x:.6f}"
            for x in (actual, original, local, actual - original, actual - local)
        ),
    ]


def report():
    source = {row["pr"]: row for row in read_csv(previous / "precursors.csv")}
    tests, scores, adapted, errors = [], [], [], []
    for pr in ["392", "396"]:
        x = source[pr]
        n = int(x["N"])
        folder = root / str(n)
        z = stored(folder / "score.log")
        if set(z) != {"D121", "D160", "D200"}:
            raise ValueError(z)
        final = stored(folder / "polish.log")["FINAL"]
        reload = stored(folder / "reload.log")["FINAL"]
        if abs(final - reload) > 1e-10:
            raise ValueError((final, reload))
        z["FINAL"] = final
        g = {}
        for tag, total in z.items():
            old, cut = [
                1e6 * (float(x[k]) - total) / n for k in ("ref_total", "cut_total")
            ]
            scores.append([n, tag, total, total / n, f"{old:.6f}", f"{cut:.6f}"])
            if tag != "FINAL":
                g[int(tag[1:])] = old
        for dim in (160, 200):
            actual = g[dim]
            forecast = []
            for fixed in (None, 3, 4):
                _, e = model(x, fixed)
                forecast.append(e(121) - e(dim))
            pred = forecast[0]
            features = [
                actual,
                actual - g[121],
                pred,
                actual - pred,
                abs(actual - pred),
                actual / pred,
                *forecast[1:],
            ]
            tests.append([n, dim, *(f"{a:.6f}" for a in features)])
            errors.append([abs(actual - a) for a in (*forecast, 0)])
        adapted.append(update(f"H{n}_R1.4", x, g))
    prior = {
        int(row["tag"][1:]): -float(row["Ha_per_atom"]) * 1e6
        for row in read_csv(previous / "results.csv")
        if row["tag"] in ["L121", "L160", "L200"]
    }
    adapted.append(update("H102_R1_retrospective", source["395"], prior))
    write(
        "energies.csv",
        "N tag total_Ha Ha_per_atom gain_vs_archived121 gain_vs_archived90",
        scores,
    )
    write(
        "tests.csv",
        "N D observed gain_vs_new121 forecast signed_error abs_error observed_over_pred p3 p4",
        tests,
    )
    write(
        "increment.csv",
        "case observed original local observed_minus_original observed_minus_local",
        adapted,
    )
    for label, col in zip(
        ("discarded_weight", "p3", "p4", "zero"), zip(*errors), strict=True
    ):
        print(label, "MAE", round(sum(col) / len(col), 6), "max", round(max(col), 6))
    for i, label in [(4, "original"), (5, "local")]:
        print(
            "increment",
            label,
            "MAE (R1.4 only)",
            sum(abs(float(row[i])) for row in adapted[:2]) / 2,
        )


if __name__ == "__main__":
    report()
