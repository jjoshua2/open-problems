"""Bond pattern the doubled-cell fits ended in: strength of each tetrahedron's strongest pairing, and dimer-carrying hexagons."""
import sys, numpy as np; sys.path.insert(0,'/home/user/pair2/research/lattice-energy-factor'); import hexagon_start as h, pair, opt, wrongphase as w
for k in ('hex','chain','rand'):
    z=np.load(f'pairs/pyro64_{k}.npz'); N,b,cells,nb,tet,of,hexs=h.geometry((2,2,4)); c=pair.Cell(N,b,1.,z['f']); s,a,hr,dg,q=w.samples(c,150); m={frozenset((int(i),int(j))):v for i,j,v in zip(c.bi,c.bj,q.mean(0))}; e=(dg+hr.sum(1)).reshape(32,-1).mean(1)
    print(k,f'e={e.mean()/N:.5f}({e.std(ddof=1)/32**.5/N:.5f})')
    for nm,T in (('up',[tuple(range(4*t,4*t+4)) for t in range(N//4)]),('down',tet)):
        P=np.array([[m[frozenset((t[p[0][0]],t[p[0][1]]))]+m[frozenset((t[p[1][0]],t[p[1][1]]))] for p in h.PAIRS] for t in T])/2; print('  ',nm,'tetrahedra: strongest pairing',P.min(1).mean().round(3),'other two',((P.sum(1)-P.min(1))/2).mean().round(3),'orientation counts',np.bincount(P.argmin(1),minlength=3))
