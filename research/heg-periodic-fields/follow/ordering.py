"""Repeat the previous physical observables on the improved chains."""

import sys

from common import get, put
from phase import interpolation, report


def order(keys):
    out = {"interpolation": interpolation()}
    for k in keys:
        d = get(k)
        out[k] = report(k, dict(n=d["n"], tw=int(d["p"][101])))
        print(k, out[k]["estimate"][[4, 7, 11, 12, 13]], flush=True)
    put("order" + keys[-1], out)


if __name__ == "__main__":
    order(sys.argv[1:])
