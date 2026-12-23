"""Recover per-chain arrays when a CLI argument previously shadowed the field."""

from pathlib import Path

from plane import bank, data, np, out
from run import ratio_by_chain

for f in Path("work/day").glob("*.npz"):
    k = f.stem
    if not Path("day/data/" + k + ".json").exists():
        continue
    d = data(k)
    if not isinstance(d.get("chains"), int):
        continue
    y = bank("day/" + k)[1]
    d["chainCount"] = d["chains"]
    d["chains"] = ratio_by_chain(y[:, :, 0], y[:, :, 1])
    d["changes"] = (np.diff(y[:, :, 4], axis=1) != 0).sum(1)
    d["valid"] = bool(d["changes"].min() > 0)
    d["original"] = True
    out(k, d)
    print(k, d["valid"], d["changes"].min(), flush=True)
