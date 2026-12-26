"""Retrospective leave-one-cell-out correction for the D160 to D200 increment only."""

from report import read_csv, root

rows = read_csv(root / "increment.csv")
ratios = [float(r["observed"]) / float(r["original"]) for r in rows]
errors = []
print("case,ratio,other_mean,predicted,observed,absolute_error")
for i, r in enumerate(rows):
    factor = sum(v for j, v in enumerate(ratios) if j != i) / (len(ratios) - 1)
    pred = float(r["original"]) * factor
    obs = float(r["observed"])
    errors.append(abs(pred - obs))
    print(
        r["case"],
        *(f"{v:.6f}" for v in (ratios[i], factor, pred, obs, errors[-1])),
        sep=",",
    )
