import numpy as np, obcs2, pair, cells, sys
L,M,b,J = cells.cell("sqo-12x12-0.3"); N=L*M
f,_ = obcs2.fbcs(L,M,False,d=float(sys.argv[2]), dxy=float(sys.argv[3]))
c=pair.Cell(N,b,J,f); x=c.start(32,3)
np.savez(sys.argv[1], f=f, x=x, name="sqo-12x12-0.3")
print("saved", sys.argv[1])
