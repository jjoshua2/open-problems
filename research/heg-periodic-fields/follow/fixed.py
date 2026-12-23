"""Direct fixed-Sz control. Use the same frozen parameters and the larger translation cell."""

from common import BCC, get, put
from evaluate import run
from results import diff


def matched():
    s = BCC("refine", kind="fixed")
    a = run(s, "fixedRefine", 558000, 1800, 1024, 6, 0.136)
    a.update(fit="refine", kind="fixed", pureMinusFixed=diff(get("final")["E"], a["E"]))
    put("fixedRefine", a)


if __name__ == "__main__":
    matched()
