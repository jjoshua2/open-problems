"""Recompute the frozen H102 one-bohr comparison from stored-state energies."""

import csv
from pathlib import Path

from forecast import model

root = Path(__file__).resolve().parent
previous = root.with_name("hchain-102-multiplets")


def load(name, tag):
    lines = [
        s.split()
        for s in (root / name).read_text().splitlines()
        if s.startswith("STORED " + tag + " ")
    ]
    [(_, _, z, e, per)] = lines
    total = float(e)
    if not abs(float(z) - 1) < 2e-8 or not abs(total / 102 - float(per)) < 1e-12:
        raise ValueError(lines)
    return total


def main():
    with (previous / "precursors.csv").open() as f:
        x = next(row for row in csv.DictReader(f) if row["pr"] == "395")
    with (previous / "results.csv").open() as f:
        v = {row["tag"]: float(row["total_Ha"]) for row in csv.DictReader(f)}
    v["L256"] = load("contract.log", "L256")
    v["P256"] = load("polish.log", "P256")
    if abs(v["P256"] - load("reload.log", "P256")) > 1e-10:
        raise ValueError("archive drift")
    p, e = model(x)
    scale = 1e6 / 102
    local = (
        scale
        * (v["L160"] - v["L200"])
        * (1 - (200 / 256) ** p)
        / ((200 / 160) ** p - 1)
    )
    actual = scale * (v["L200"] - v["L256"])
    print("increment from L200", round(actual, 6))
    for name, val in [("old", e(200) - e(256)), ("local", local), ("zero", 0.0)]:
        print(name, "pred", round(val, 6), "abs error", round(abs(val - actual), 6))
    for tag in ["L256", "P256"]:
        total = v[tag]
        print(tag, total, total / 102)
        for ref, base in [
            ("K121", float(x["ref_total"])),
            ("compressed", float(x["cut_total"])),
            ("P200", v["P200"]),
        ]:
            print("gain vs", ref, round(scale * (base - total), 6))
    print("single-site gain", round(scale * (v["L256"] - v["P256"]), 6))


if __name__ == "__main__":
    main()
