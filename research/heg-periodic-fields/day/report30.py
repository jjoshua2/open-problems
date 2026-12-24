"""Same-coefficient repeats and the sign of the response around the training density."""

from plane import State, data, out, np
from extension import locked
from combine import diff, equal, pool


def pool30(n):
    levels = {}
    groups = {}
    for k in ["Gas", "WC"]:
        for t in ["10", "11"]:
            a, b = [f"{s}{k}{n}t{t}" for s in ["new", "echo"]]
            assert data(a)["rs"] == data(b)["rs"] == 30
            z = locked([a, b])
            z["repeatMinusFirst"] = diff(data(b)["E"], data(a)["E"])
            z["Bragg"] = equal(*[data("order_" + i)["values"][6] for i in (a, b)])
            groups[k + t] = z
    for t, opposite in [("10", "11"), ("11", "10")]:
        r = {}
        for k in ["Gas", "WC"]:
            z = groups[k + t]
            r[k] = z["E"]
            r[k + "Bragg"] = z["Bragg"]
            r[k + "W"] = groups[k + opposite]["winding"]
        r["fluidMinusCrystal"] = diff(r["Gas"], r["WC"])
        r["windingGap"] = diff(r["GasW"], r["WCW"])
        levels[t] = r
    levels["mean"] = {k: equal(levels["10"][k], levels["11"][k]) for k in levels["10"]}
    print(n, levels["mean"], flush=True)
    return dict(groups=groups, levels=levels)


def law():
    # A difference odd in rs-32 probes a remaining reference gradient.
    stages = data("survey_full")["stages"]
    table = {}
    for n in (64, 128):
        t = "10" if n == 64 else "mean"
        for k in ("cP", "cS", "gP", "gS", "gH"):
            a, b = [
                stages[f"{n}_{r}"]["estimates"][t]["law" + k] for r in [31, 33]
            ]
            v = dict(odd=diff(b, a)/2, even=equal(b, a))
            fit = k[0] + str(n) + k[1]
            f, g = [data(fit + str(r)) for r in (31, 33)]
            grad = (np.array(f["rawGradient"]) - f["gradient"]) * (31 / 32)**2
            delta = (np.array(g["dw"]) - f["dw"]) / 2
            v["trainLinear"] = -2 * grad @ delta
            table[fit] = v
    return table


def scale():
    stages = data("survey_full")["stages"]
    a, b = [np.linalg.norm(2 * np.pi * np.linalg.inv(State(n).L.T)[1]) for n in (64, 128)]
    z = {}
    for r in (30, 31, 32, 33):
        for tag in ["cCost", "gCost"]:
            x, y = [np.array(stages[f"{n}_{r}"]["estimates"]["10"][tag]) for n in (64, 128)]
            pred = x * (b / a)**2
            z[f"{r}_{tag}"] = dict(
                small=x, large=y, predicted=pred, actualMinusPred=diff(y, pred),
                smallReduced=x * r**2 / a**2, largeReduced=y * r**2 / b**2,
            )
    return dict(q64=a, q128=b, estimates=z)


if __name__ == "__main__":
    out("report30", dict(small=pool30(64), large=pool30(128), response=law(), scaling=scale()))
