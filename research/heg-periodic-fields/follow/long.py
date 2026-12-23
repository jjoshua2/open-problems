"""Longer holdout, prompted by kinetic balance on refined2. Include every run."""

from common import BCC, get, put
from evaluate import run
from results import combine, diff


def confirm():
    a = run(BCC("refine"), "longRefine", 559000, 3000, 1152, 6, 0.136)
    a.update(fit="refine", short=False)
    put("longRefine", a)
    out = combine(["refined", "refined2", "longRefine"])
    out["pureMinusFixed"] = diff(out["E"], get("fixedRefine")["E"])
    out["gainVsLong"] = diff(get("long3")["E"], out["E"])
    put("confirmed", out)
    print(out)


if __name__ == "__main__":
    confirm()
