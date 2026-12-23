"""Average fitted parameters to share information between the two final twists."""

import sys

from plane import data, np, out


def average(prefix, label, amp=""):
    fits = [prefix + s + amp for s in ("10", "11")]
    a, b = map(data, fits)
    for field in ("spin", "n", "rs", "basis", "names"):
        assert a[field] == b[field]
    c = {k: a[k] for k in ("spin", "n", "rs", "basis", "names")}
    c.update(
        train=[a["train"], b["train"]],
        children=fits,
        w=np.mean([a["w"], b["w"]], axis=0),
    )
    for i, d in enumerate((a, b)):
        q = data(d["train"])
        assert (
            q["tw"] == i
            and q["valid"]
            and q["spin"] == c["spin"]
            and q["rs"] == c["rs"]
        )
    if "params" in a:
        u, v = np.array(a["params"]), np.array(b["params"])
        assert u[101] == 0 and v[101] == 1
        v[101] = 0
        c["params"] = (u + v) / 2
        c["halfDiffNode"] = (u - v)[[0, 73, 75, 77, 79, 95, 96, 97]] / 2
    out(label + amp, c)
    print(fits, "->", label + amp, flush=True)


if __name__ == "__main__":
    average(*sys.argv[1:])
