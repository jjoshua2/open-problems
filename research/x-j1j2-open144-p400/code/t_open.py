import numpy as np, obcs2, pair, cells, time
L=M=12
for stag in (0.,):
    f, off = obcs2.fbcs(L, M, False, dxy=.2, stag=stag); print("open offdiag", off, "sym", np.abs(f-f.T).max())
L, M, b, J = cells.cell("sqo-12x12-0.3"); print(len(b), J.min(), J.max())
N=L*M
f, off = obcs2.fbcs(L, M, False, dxy=.2)
c = pair.Cell(N, b, J, f)
t=time.time(); x = c.start(16, 1); x, o, a, xs = c.run(x, pair.HOST, 3, 60, 40, 2, 0, mode=0)
print("open bcs host E/N %.6f(%.6f)" % tuple(q/N for q in pair.mean_se(o[...,0])), "var/N", o[...,0].var()/N, time.time()-t)
# marshall check: sign of det vs marshall
