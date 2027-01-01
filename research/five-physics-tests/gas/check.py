"""Independent direct Fock space action at the smallest cells, no symmetry reduction."""
from itertools import product,combinations
import math,collections
def test(dim,n,cut):
    vol=n*math.pi*(1 if dim==2 else 4/3)
    dk=2*math.pi/vol**(1/dim)
    f=(n/(2*math.pi if dim==2 else 8*math.pi/3))**(1/dim)
    def sq(t):return sum(x*x for x in t[:-1])
    basis=sorted([q for q in product(*([range(-5,6)]*dim+[[0,1]])) if sq(q)<=(cut*f)**2],key=sq)
    assert sq(basis[n])!=sq(basis[n-1]); m=len(basis)
    eps=[sq(b)*dk**2/2 for b in basis]
    groups=collections.defaultdict(list)
    for i,j in combinations(range(m),2):
        groups[tuple(x+y for x,y in zip(basis[i],basis[j]))].append((i,j))
    def v(a,i):
        k=math.dist(basis[a][:-1],basis[i][:-1])*dk
        if basis[a][-1]!=basis[i][-1] or k==0:return 0
        return (2 if dim==2 else 4)*math.pi/vol/k**(dim-1)
    scat=collections.defaultdict(list)
    for group in groups.values():
        for (i,j),(a,b) in product(group,repeat=2):
            if i>=n or (i<n and j<n and a<n and b<n) or len({a,b,i,j})!=4:continue
            z=v(a,i)-v(a,j)
            if z:scat[i,j].append((a,b,z))
    def moves(s,rank):
        occ=[i for i in range(m) if s>>i&1]
        for i,j in combinations(occ,2):
            for a,b,t in scat[i,j]:
                if s>>a&1 or s>>b&1:continue
                u=s;sign=1
                for k in [i,j,b,a]:
                    if (u&((1<<k)-1)).bit_count()%2:sign=-sign
                    u^=1<<k
                if (u>>n).bit_count()==rank:yield u,sign*t,eps[a]+eps[b]-eps[i]-eps[j],j>=n
    x=collections.defaultdict(complex);d={}
    e=0.
    for w,u,D,_ in moves((1<<n)-1,2):
        e+=u*u/D
        for y,v0,D2,p in moves(w,3):
            x[y]-=v0*u/D*(1 if p else 1j);d[y]=D+D2
    r=[e/n]+[math.fsum(fun(z)**2/d[y] for y,z in x.items())/n for fun in (lambda z:z.real,lambda z:z.imag,lambda z:z.real+z.imag)]
    print(dim,n,cut,len(x),r,flush=True)
    return r
for row in open('direct.txt'):
    dim,n,cut,*rest=map(float,row.split())
    if n>18 or cut>2:continue
    r=test(int(dim),int(n),cut)
    assert all(math.isclose(a,b,rel_tol=1e-10) for a,b in zip(r,rest[3:7])),rest[3:7]
print("PASS")
