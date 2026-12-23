"""Independent signed overlap ratios, gradient energy and zero-mean controls."""

import json
import sys
from pathlib import Path

import numpy as np


def read(tag):
    files = sorted(Path("work/day").glob(tag + "-*.npz"))
    assert len(files) == 12
    data = []
    for f in files:
        with np.load(f) as a:
            data.append({k: a[k] for k in a.files if k != "x"})
    return {
        k: np.array([a[k] for a in data])
        if k in ("spec", "rss", "seconds")
        else np.concatenate([a[k] for a in data])
        for k in data[0]
    }


def write(tag, x):
    Path("day/data/" + tag + ".json").write_text(
        json.dumps(x, indent=1, allow_nan=False, default=lambda a: a.tolist()) + "\n"
    )


def mean(v):
    return np.r_[v.mean(), v.std(ddof=1) / np.sqrt(len(v))]


def fit():
    a = read("adapt")
    y = a["y"].reshape(-1, a["y"].shape[-1])
    w = y[:, 0]
    E = y[:, 1]
    x = y[:, 3:]
    z = (E - np.average(E, weights=w)) * w
    F = x * w[:, None]
    H = F.T @ F
    b = np.linalg.solve(H + 3e-5 * np.diag(np.diag(H)), F.T @ z)
    out = dict(
        fit="adapt",
        coeff=b,
        trainSD=[z.std() / w.mean(), (z - F @ b).std() / w.mean()],
        spec=a["spec"],
        peakKiB=a["rss"].max(),
        sec=a["seconds"].max(),
    )
    write("control3", out)
    print("fit", out["trainSD"], flush=True)


def obs(y, wt, seconds):
    b, l = y.shape
    a = (y * wt).sum(1)
    u = wt.sum(1)
    rat = a.sum() / u.sum()
    loo = (a.sum() - a) / (u.sum() - u)
    z = (y - rat) * wt / wt.mean()
    cor = [(z[:, i:] * z[:, :-i]).mean() / np.mean(z**2) for i in range(1, min(161, l))]
    tau = 1
    for i in range(0, len(cor) - 1, 2):
        if sum(cor[i : i + 2]) <= 0:
            break
        tau += 2 * sum(cor[i : i + 2])
    r = z.mean(1).reshape(-1, 4)
    return dict(
        value=[rat, loo.std() * np.sqrt(b - 1)],
        chains=a / u,
        variance=z.var(),
        lag=cor[:8],
        tau=tau,
        essPerSec=b * l / tau / seconds,
        steps=mean(r[:, :2].mean(1) - r[:, 2:].mean(1)),
        starts=mean(r[:, [0, 3]].mean(1) - r[:, 1:3].mean(1)),
        time=mean(z[:, : l // 2].mean(1) - z[:, l // 2 :].mean(1)),
        q=np.quantile(abs(z), [0.99, 0.999, 1]),
    )


def report(tags):
    b = np.array(json.loads(Path("day/data/control3.json").read_text())["coeff"])
    jobs = [read(tag) for tag in tags]
    seconds = sum(j["seconds"].max() for j in jobs)
    y = np.concatenate([a["y"] for a in jobs])
    k = np.concatenate([a["k"] for a in jobs])
    w = y[:, :, 0]
    E = y[:, :, 1]
    control = y[:, :, 3:] @ b
    out = dict(
        tags=tags,
        spec=np.concatenate([a["spec"] for a in jobs]),
        draws=E.size,
        raw=obs(E, w, seconds),
        controlled=obs(E - control, w, seconds),
        stein=obs(control, w, seconds),
        kinetic=obs(y[:, :, 2], w, seconds),
        ESS=w.mean() ** 2 / (w * w).mean(),
        tail=np.quantile(abs(w / w.mean()), [0.99, 0.999, 1]),
        neg=(w < 0).mean(),
        histogram=np.bincount(k.ravel(), minlength=28),
        minSpan=np.ptp(k, 1).min(),
        color=obs(abs(k - 13.5), np.ones_like(w), seconds),
        acceptance=np.concatenate([a["accept"] for a in jobs]).mean(0),
        seconds=seconds,
        peakKiB=sum(jobs[0]["rss"] * 0 + np.stack([a["rss"] for a in jobs]).max(0)),
    )
    out["vsNative"] = [
        out["controlled"]["value"][0] + 8466.777001149523,
        np.hypot(out["controlled"]["value"][1], 0.17539504568423578),
    ]
    write("oracle" + "-".join(tags), out)
    print(
        tags,
        *[out[k]["value"] for k in ["raw", "controlled", "stein"]],
        out["ESS"],
        out["tail"],
        flush=True,
    )


if __name__ == "__main__":
    if sys.argv[1] == "fit":
        fit()
    else:
        report(sys.argv[1:])
