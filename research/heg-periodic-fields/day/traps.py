"""Forensic comparison of a fourth gas fit with two different pinned start families."""

from plane import data, out, bank, np
from joint2 import trial
from diagnose import batches


def measure(k):
    d = data(k)
    s = trial(d, "last128")
    x, y = bank("day/" + k)
    a = trial(d, "localGas128")
    records = []
    for z in x[:, ::16]:
        v = s.ev(z, 2)
        u = a.ev(z, 1)
        p = s.p.copy()
        s.p[42:73] = 0.
        q = s.ev(z)
        s.p[:] = p
        records.append(np.c_[v[:, 0], v[:, 0] - u[:, 0], v[:, 0] - q[:, 0],
                             v[:, 4], s.kinetic(v), s.kinetic(u)])
    z = np.stack(records)
    changes = np.array(d["changes"]) / (d["count"] - 1)
    slow = changes < .2
    idx = np.arange(len(x)) % 2 == 0 if k.startswith("recover") else slow
    result = dict(
        fields=["log", "logMinusThird", "extraBlock", "V", "T", "Tthird"],
        means=z.mean(1), q05=np.quantile(z, .05, 1), q95=np.quantile(z, .95, 1),
        moved=changes, slow=slow, restartFamily=idx, energy=y[:, :, 1].mean(1),
        allDiagnosticE=d["E"], energyLag=d["energy"]["lag"],
        split=d["energy"]["starts"], time=d["energy"]["time"],
        lagBalance=batches(y[:, :, 3]),
    )
    print(k, changes.min(), d["E"], result["split"], z[idx].mean((0,1)), z[~idx].mean((0,1)), flush=True)
    return result


if __name__ == "__main__":
    out("traps", {k+t: measure(k+t) for t in ("10", "11") for k in ("fourGas128t","recover")})
