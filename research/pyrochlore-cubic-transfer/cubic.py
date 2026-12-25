"""The identities of pyro_finite_orbits.py on any periodic cell: cells of the diamond lattice are FCC translations (x1,x2,x3) modulo the rows of a matrix. Cubic cells L x L x L: rows L(-1,1,1), L(1,-1,1), L(1,1,-1).
python3 cubic.py [L ...]: 4 s for L = 2, 10 s for L = 3, 40 s for L = 4, on one core"""
import os,sys
from itertools import product
src=open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'pyro_finite_orbits.py')).read()
a=" def shift(x,d,s):return tuple((u+s*v)%w for u,v,w in zip(x,d,ext))\n cells=list(product(*(range(n) for n in ext)));vertices"; assert src.count(a)==1
b=" shift=lambda x,d,s:ext.rep(tuple(u+s*v for u,v in zip(x,d)))\n cells=ext.cells;vertices"; g={'__name__':'orbits'}; exec(compile(src.replace(a,b),'orbits','exec'),g); check=g['check']; D=g['D']
class Cell:
    """integer triples modulo the rows of M, by the Hermite form of M"""
    def __init__(s,M):
        M=[list(r) for r in M]
        for c in range(3):          # lower rows get zeros in column c
            while True:
                r=[i for i in range(c,3) if M[i][c]]; r.sort(key=lambda i:abs(M[i][c])); M[c],M[r[0]]=M[r[0]],M[c]
                if len(r)==1: break
                for i in range(c+1,3): q=M[i][c]//M[c][c]; M[i]=[x-q*y for x,y in zip(M[i],M[c])]
            if M[c][c]<0: M[c]=[-x for x in M[c]]
        s.H=M; s.cells=list(product(*(range(M[c][c]) for c in range(3)))); assert len({s.rep(x) for x in s.cells})==len(s.cells) and all(s.rep(x)==x for x in s.cells)
    def rep(s,x):
        x=list(x)
        for c in range(3): q=x[c]//s.H[c][c]; x=[u-q*v for u,v in zip(x,s.H[c])]
        return tuple(x)
def stars(cell):
    """every tetrahedron with its four neighbours: sixteen different spins, each spin in two tetrahedra, six neighbours for every spin"""
    shift=lambda x,d,s:cell.rep(tuple(u+s*v for u,v in zip(x,d))); spin=lambda v,i:(v[1] if v[0]==0 else shift(v[1],D[i],-1),i); step=lambda v,i:(1-v[0],shift(v[1],D[i],1-2*v[0])); V=[(s,x) for x in cell.cells for s in (0,1)]; near={}
    for v in V:
        t=[spin(v,i) for i in range(4)]; assert len(set(t))==4 and len(set(t).union(*({spin(step(v,i),j) for j in range(4)} for i in range(4))))==16
        for i in t: near.setdefault(i,set()).update(set(t)-{i})
    assert len(near)==4*len(cell.cells) and all(len(z)==6 for z in near.values()); return near
def by_distance(L):
    """neighbours at the shortest distance on the cubic torus of side 4L (units of a quarter of the cubic cell), 16 L^3 sites, from coordinates alone"""
    m=4*L; S=[tuple((f[k]+b[k])%m for k in range(3)) for f in {tuple((2*(y+z)%m,2*(x+z)%m,2*(x+y)%m)) for x,y,z in product(range(2*L),repeat=3)} for b in ((0,0,0),(0,1,1),(1,0,1),(1,1,0))]; assert len(set(S))==16*L**3; at=set(S)
    return {s:{q for d in product((-1,0,1),repeat=3) if sorted(map(abs,d))==[0,1,1] for q in [tuple((u+v)%m for u,v in zip(s,d))] if q in at} for s in S}
def same_lattice(near,L):
    """the cell used by `check` has the bonds of the cubic torus: map site i of the cell x to the position x1 (0,2,2) + x2 (2,0,2) + x3 (2,2,0) + basis vector i"""
    m=4*L; at=lambda s: tuple((2*(sum(s[0])-s[0][c])+((0,0,0),(0,1,1),(1,0,1),(1,1,0))[s[1]][c])%m for c in range(3)); B=by_distance(L); assert len({at(s) for s in near})==len(B)==len(near) and all({at(q) for q in near[s]}==B[at(s)] for s in near)
if __name__=='__main__':
    for e in ((2,2,3),(4,4,4)): c=Cell([[e[0],0,0],[0,e[1],0],[0,0,e[2]]]); stars(c); print('primitive',e,check(c),flush=True)
    for L in map(int,sys.argv[1:] or (2,3,4)): c=Cell([[-L,L,L],[L,-L,L],[L,L,-L]]); same_lattice(stars(c),L); print('cubic',L,check(c),flush=True)
