"""Remove the stripe star from the bond statistic, then transfer the regression."""

import sys

from common import get, put
from phase import report


def audit(keys):
    train = report("Trepeat", omit_stripe=True)
    beta = complex(*train["estimate"][14:16, 0])
    print("Trepeat", train["estimate"][[6, 7, 11, 12]], beta, flush=True)
    out = {"Trepeat": train}
    for k in keys:
        d = get(k)
        out[k] = report(
            k, dict(n=d["n"], tw=int(d["p"][101])), omit_stripe=True, slope=beta
        )
        print(k, out[k]["estimate"][[6, 7, 11, 12, 16, 17]], flush=True)
    put("noM" + keys[-1], out)


if __name__ == "__main__":
    audit(sys.argv[1:])
