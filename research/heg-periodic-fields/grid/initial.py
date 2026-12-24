"""Predeclare the density and size transfer. Does not read a measurement."""
import numpy as np
from plane import data, out


def label(phase, n, rs, stage):
    return f"grid{phase}{n}r{rs}{stage}"


def initial(phase, n, rs):
    key = "cap128" if phase == "G" else f"localWC{n}"
    model = data(key)
    mesh = data("localGas64") if (phase,n) == ("G",64) else model
    assert model["rs"] == mesh["rs"] == 30
    assert mesh["basis"] == {"cut":1.3,"mesh":n}
    p = np.array(model["params"])
    if n != model["n"]:
        assert n == 64 and phase == "G"
        p[[39, 72, 98, 99]] *= .5
    p[101] = 0
    p[1:19] *= np.sqrt(rs/30.)
    name = label(phase,n,rs,"A")
    d = dict(n=n, spin=mesh["spin"], rs=rs, basis=mesh["basis"], names=mesh["names"],
             params=p, w=np.array(mesh["w"])*np.sqrt(rs/30.), parent=key,
             meshSource=key if model is mesh else "localGas64")
    if phase == "G":
        d.update(ceiling=-7.5*n/128, inverseWidth=256/n)
    out(name, d)
    return name


if __name__ == "__main__":
    import gasbuild, scalar
    gasbuild.build(64, capped=True)
    scalar.make(64, capped=True)
    for n in (64,128):
        for r in range(30,34):
            for a in ("G","C"):
                print(initial(a,n,r))
