"""Shell filling of the polarized 27-electron cells: bcc 27 0 is open shell, sc 27 0 is closed shell."""
import sys, numpy as np
sys.path.insert(0, sys.argv[1] if len(sys.argv) > 1 else '.')
import derive as d
for lat in ('bcc', 'sc'):
    w = np.array(sorted(d.vectors(lat, 40), key=lambda v: (sum(x * x for x in v), v))); n2 = (w ** 2).sum(1)
    vals, cnt = np.unique(n2, return_counts=True); cum = np.cumsum(cnt)
    print(lat, ' '.join(f'|n|^2={v}:{c}(cum {cc})' for v, c, cc in list(zip(vals, cnt, cum))[:7]))
    print(lat, '27th wave |n|^2 =', n2[26], ' 28th wave |n|^2 =', n2[27], '->', 'closed shell' if n2[27] > n2[26] else 'OPEN shell')
