"""Find a floor and write its certificate.
usage: python3 run.py NAME MODEL PARAMETERS n0 SHAPE ITERATIONS [T=.. mu=.. alpha=.. | start=NAME ..]
       python3 run.py U12 hubbard 12,0 7/8 box8 25 T=.09 mu=2.3 alpha=.3      then: python3 check.py certificates/U12.npz
MODEL: hubbard U,t2; tj J; chain U (Hubbard).  n0: density where the floor is best.  T, mu: starting values (without them the run continues from
build/NAME.pkl, or from the run given as start); alpha: step length for the operators X."""
import math, os, sys, time
from fractions import Fraction as Fr
import numpy as np
import export, models
from search import Problem

HERE = os.path.dirname(os.path.abspath(__file__))
BOX = [(-1, 0), (0, -1), (-1, -1), (1, -1), (0, -2), (-1, -2), (1, -2)]         # with (0, 0): 3 x 3 sites without a corner
SHAPES = dict(cross5=BOX[:4], star5=BOX[1:5], six=BOX[:5], seven=BOX[:6], box8=BOX, ten=BOX + [(-2, -1), (0, -3)], ten_b=BOX + [(-2, 0), (1, -3)], ten_c=BOX + [(-1, -3), (-2, -2)],
              row7=[(-k,) for k in range(1, 7)], row8=[(-k,) for k in range(1, 8)])


def main(name, kind, par, n0, shape, its, **more):
    t, par = time.time(), [str(Fr(x)) for x in par.split(",")]
    lat, model = getattr(models, kind)(*(float(Fr(x)) for x in par))
    c = (0,) * len(lat.basis[0])
    P = SHAPES[shape] + [c]
    big = len(P) > (6 if model[0] == "hubbard" else 8)
    p = Problem(lat, model, float(Fr(n0)), [(P, [c])], dt=np.float32 if big else np.float64)
    if "T" in more: p.start(float(more.pop("T")), float(more.pop("mu")))
    else: p.start(1., 0.); p.load(os.path.join(HERE, "build", more.pop("start", name) + ".pkl"))
    save = os.path.join(HERE, "build", name + ".pkl")
    if its: p.run(1e9, maxit=its, clip=1e-6 if big else 1e-7, tol=2e-4, save=save, m=12, cold=.005, precision=np.float32 if big else None, **{k: float(x) for k, x in more.items()}); p.save(save)
    export.round_X(p)
    v = p.refine(0, 6 if big else 25, clip=1e-6 if big else 1e-7, m=8 if big else 20, precision=np.float32 if big else None)
    print(f"{name}: value {p.value if its else float('nan'):.6f}, certificate {v:.6f} at n = {n0}, {export.export(p, [kind] + par, os.path.join(HERE, 'certificates', name + '.npz'))} bytes, {time.time() - t:.0f} s", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:6], int(sys.argv[6]), **dict(x.split("=") for x in sys.argv[7:]))
