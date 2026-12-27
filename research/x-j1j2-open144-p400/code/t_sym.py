import numpy as np, obcs2
L=M=12; N=144
f, off = obcs2.fbcs(L, M, False, d=.5, dxy=.2)
I=np.arange(N); x,y=I//M, I%M
def show(name, p):
    g = f[np.ix_(p,p)]
    print(name, "diff+", np.abs(g-f).max(), "diff-", np.abs(g+f).max(), "corr", np.corrcoef(g.ravel(), f.ravel())[0,1])
show("refl y", x*M + (M-1-y))
xx,yy=y, L-1-x; show("rot90", xx*M+yy)
show("transpose sites", None) if False else None
print("f vs fT", np.abs(f-f.T).max())
# C4 about center: maybe dxy term breaks?
f2, _ = obcs2.fbcs(L, M, False, d=.5, dxy=0.)
g = f2[np.ix_(xx*M+yy, xx*M+yy)]
print("dxy0 rot diff+", np.abs(g-f2).max(), "diff-", np.abs(g+f2).max())
f3, _ = obcs2.fbcs(L, M, False, d=.5, dxy=0., floor=0.)
g = f3[np.ix_(xx*M+yy, xx*M+yy)]
print("floor0 rot diff+", np.abs(g-f3).max(), "diff-", np.abs(g+f3).max(), "max", np.abs(f3).max())
# diagonal of rotation: look at a few
