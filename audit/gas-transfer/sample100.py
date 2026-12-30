"""New frozen-parent bank for the transfer. No alternative affects sampling."""

from pathlib import Path
import json
import numpy as np
from bank import sample
from engine import Engine
from states30 import load


def main():
    I, models = load(100)
    errors = json.loads(Path("check-parent.json").read_text())
    assert errors["rs"] == 100 and np.all(
        np.abs(errors["errors"]["parent"]) < [1e-6, 1e-6, 1e-4, 1e-4, 1e-4, 1e-4]
    )
    p = models["parent"]
    base = Engine(I, p, "double")
    x = (np.random.default_rng(1006403).random((8, 64, 3)) * base.cell.box * 100).reshape(8, -1)
    a = base.energy(p, x)
    z = models["zero"]
    b = Engine(I, z, "double").energy(z, x)
    for i, tol in enumerate([1e-11, 1e-8, 0, 1e-6, 1e-6]):
        np.testing.assert_allclose(a[i], b[i], atol=tol, rtol=0)
    for name in ("full", "move", "amplitude"):
        np.savez_compressed(name + ".npz", **models[name])
    print("zero-stage agreement on 8 positions", flush=True)
    sample("base100", p, 1006401, 48, 256, instance=I)


if __name__ == "__main__":
    main()
