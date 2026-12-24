"""Remove just the imposed Fourier pair in the disjoint bond statistic."""

from plane import data, out
from phase import report
import sys


def measure(key):
    source = "paired_" + key if key.startswith("domain") else key
    d = data(key)
    assert d["valid"] and d["rs"] == 32
    selected = {
        "quarter": [0, 0.25],
        "half": [0.5, 0],
    }
    if key.startswith("domain"):
        assert data(d["fit"])["pattern"] == "quarter"
    full = data("order_" + key)["quadrupole"]
    result = dict(reference=full, modes=selected)
    for k, v in selected.items():
        t = report("day/" + source, d, samples=128, omit_axis=v)
        assert t["measurements"] == full["measurements"]
        result[k] = t
    out("axisdrop_" + key, result)
    print(key, [result[t]["estimate"][7] for t in ["reference", *selected]], flush=True)


if __name__ == "__main__":
    for k in sys.argv[1:]:
        measure(k)
