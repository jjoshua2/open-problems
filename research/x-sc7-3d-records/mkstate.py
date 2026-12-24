import numpy as np, sys
from read_dump import read
from expand import expand
K, occ, V = read(sys.argv[1]); rs = float(sys.argv[2]); thr = float(sys.argv[3]); out = sys.argv[4]
D, c = expand(K, occ, V[rs], thr)
np.savez(out, K=K, D=D, c=c, thr=thr, rs=rs); print(out, 'dets', len(D), 'norm', (c*c).sum())
