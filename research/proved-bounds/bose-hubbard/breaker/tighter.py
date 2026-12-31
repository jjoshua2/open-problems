"""A suggestion, not part of the verdict: the same certificates prove more if step 9 does not use <E22>, <E33>, <R> <= 1.

In the ground state U <n(n-1)/2> = E/N + 4 <b_i' b_j> <= 0 + 4 (one boson on every site has energy 0; |<b_i' b_j>| <= <n> = 1).
So <E22> + 3 <E33> + 1.5 <R> <= 4 / U, and the uncovered amounts d22, d33, dR cost at most max(d22, d33/3, dR/1.5) * 4 / U.

    python3 tighter.py L16_U16.8 ...
"""
import sys
import numpy as np
import own
for cell in sys.argv[1:]:
    code, r, size, d, info, ops, _ = own.rest_of(cell)
    names = [own.decode(c) for c in code]
    single = [names.index([(0, 0, q)]) for q in ("E22", "E33", "R")]
    need = np.zeros(4)
    for m in np.nonzero(r < 0)[0]:
        if m and m not in single: need += float(-r[m]) * own.price(code[m])
    miss = np.maximum(need[:3] - r[single].astype(float), 0)
    old = need[3] + miss.sum()
    new = need[3] + max(miss / np.array([1, 3, 1.5])) * 4 / info["U"]
    print(f"{cell}: constant {float(r[0]):.9f}, uncovered {miss}, paid {old:.3e} -> {new:.3e}, floor {float(r[0])-1.001*old-1e-12:.8f} -> {float(r[0])-1.001*new-1e-12:.8f}", flush=True)
