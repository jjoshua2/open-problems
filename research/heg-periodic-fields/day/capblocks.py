"""Independent job-stratified time-block errors for the 128/30 comparison."""

from plane import data, np, out


def check(keys, steps):
    rows = []
    for key in keys:
        with np.load("work/day/" + key + ".npz") as f:
            y = f["rows"]
        w = y[:, :, 0]
        rows.append(np.stack([w, w*y[:, :, 1]], axis=2))
    z = sum(a.sum((0,1)) for a in rows)
    e = z[1]/z[0]
    var = 0.
    for r in rows:
        u = (r[:, :, 1]-e*r[:, :, 0])/z[0]
        k = r.shape[1]//steps
        h = np.concatenate([v.sum(1) for v in np.array_split(u,k,axis=1)])
        var += h.var(ddof=1)*len(h)
    return [e, np.sqrt(var)]


if __name__ == "__main__":
    results = {}
    for n in (64,128,256,512):
        a = np.array([check(["freshCap"+t], n) for t in ("10","11")])
        b = np.array([check([k+"WC128t"+t for k in ("new","echo")], n) for t in ("10","11")])
        gain = [(b[:,0]-a[:,0]).mean(), np.linalg.norm([a[:,1], b[:,1]])/2]
        print(n, gain)
        results[n] = dict(gas=a, crystal=b, gain=gain)
    out("capBlocks", results)
