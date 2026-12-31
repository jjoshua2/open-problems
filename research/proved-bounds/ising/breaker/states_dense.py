"""The identity of states.py on states with about half of the spins in |l>: random background, random changes on a patch.   python3 states_dense.py 3.05 [seed]"""
import sys
sys.argv = [sys.argv[0], sys.argv[1], "0"] + sys.argv[2:]
from states import *

seed = int(sys.argv[3]) if len(sys.argv) > 3 else 1
rng = np.random.default_rng(100 + seed)
for filling in (0.5, 0.25):
    t = time.time()
    base = sum(1 << i for i in range(64) if rng.random() < filling)
    corner = (rng.integers(8), rng.integers(8))
    sites = [8 * ((corner[0] + x) % 8) + (corner[1] + y) % 8 for x in range(3) for y in range(3)]
    conf = {base ^ (bin(base).count("1") & 1)}
    b0 = next(iter(conf))
    while len(conf) < 14:
        conf.add(b0 ^ sum(1 << int(i) for i in rng.choice(sites, 2 * rng.integers(1, 4), replace=False)))
    conf = np.array(sorted(conf), dtype=np.uint64)
    assert all(bin(int(c)).count("1") % 2 == 0 for c in conf)
    amp = rng.normal(size=len(conf))
    o = evaluate(conf, amp, float(h))
    print(f"h {h} dense state, {np.mean([bin(int(c)).count('1') for c in conf]):.1f} of 64 spins in l, {len(conf)} configurations: E/N {o[0]:.6f}  forms {o[1]:.4f} {o[2]:.4f} {o[3]:+.5f} {o[4]:+.5f}"
          f"  stationarity {o[5]:+.2e}  rest {o[6]:.5f}  MISS {o[0] - o[6] - o[1:6].sum():.1e}   {time.time()-t:.0f}s", flush=True)
