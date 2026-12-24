"""Pair-only theory files (derive.py ... 47 47 10 0) list S and T for all 54 stars and no three-electron terms.
Keep S, T only for the 10 S/T stars of the engine ranges 47 47 10 10 6 0 (as the full theory files do) and add zero 3v, 3a terms,
so that pack.py writes the same shapes as for the full theory states. usage: trim_paironly.py in.txt out.txt"""
import sys
src, dst = sys.argv[1], sys.argv[2]; out = []
for l in open(src):
    w = l.split()
    if w and w[0] in ('S', 'T') and int(w[2]) >= 10: continue
    out.append(l)
names = sorted({a * 100 + b for a in range(6) for b in range(6)})
for a in range(6):
    for b in range(a, 6):
        out.append('3v %d %d 0\n3a %d %d 0\n' % (a, b, a, b))
open(dst, 'w').writelines(out)
