import numpy as np, obcs2, d4, fit, pair, cells
L, M, b, J = cells.cell("sqo-12x12-0.3"); N=144
f, off = obcs2.fbcs(L, M, False, d=.5, dxy=.2)
cls, sg = d4.classes_d4(L, M); K=cls.max()+1
v = fit.project(f, cls, sg, K); t = fit.table(v, cls, sg)
print("proj diff", np.abs(t-f).max(), np.abs(f).max())
# check symmetry of f under D4
I=np.arange(N); x,y=I//M, I%M
p = y*M + (L-1-x)
print("rot diff", np.abs(f[np.ix_(p,p)]-f).max())
for ff in (f, t):
    c = pair.Cell(N, b, J, ff); xx = c.start(8, 1); xx, o, a, xs = c.run(xx, pair.HOST, 3, 40, 20, 2, 0, mode=0)
    print(pair.mean_se(o[...,0])[0]/N)
