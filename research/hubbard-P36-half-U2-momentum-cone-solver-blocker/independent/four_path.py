from itertools import combinations,product
# Exact arithmetic in Q[z]/(z^2-z+1), z=exp(i*pi/3); no float.
def mul(a,b):
    x,y=a;u,v=b
    return x*u-y*v,x*v+y*u+y*v
powers=[(1,0)]
for _ in range(6):powers.append(mul(powers[-1],(0,1)))
assert powers[-1]==(1,0)
for dx,dy in product(range(6),repeat=2):
    xs=[powers[(dx*x+dy*y)%6] for x,y in product(range(6),repeat=2)]
    assert (sum(a for a,b in xs),sum(b for a,b in xs))==((36,0) if dx==dy==0 else (0,0))
def act(m,p,q):
    assert m>>q&1 and not m>>p&1
    # Independent explicit annihilation then insertion parity.
    s=(-1)**((m&((1<<q)-1)).bit_count())
    m^=1<<q
    s*=(-1)**((m&((1<<p)-1)).bit_count())
    m|=1<<p
    return m,s
def path(m,p,q,r,s):
    m,a=act(m,p,q);m,b=act(m,r,s)
    return m,a*b
mom=list(product(range(6),repeat=2))
eps=(-2,-1,1,2,1,-1)
e=[eps[x]+eps[y] for x,y in mom]
pairs=list(combinations(range(36),2))
n=0;vanishing=0;alltuples=0
for q,s in pairs:
    for p,r in pairs:
        if len({q,s,p,r})!=4:continue
        if tuple((mom[q][i]+mom[s][i]-mom[p][i]-mom[r][i])%6 for i in (0,1))!=(0,0):continue
        alltuples+=1
        others=[j for j in range(36) if j not in {q,s,p,r}]
        # Structural sign test at fixed p=18, choose 16 spectators deterministically.
        m=(1<<q)|(1<<s)|sum(1<<j for j in others[:16])
        out=[path(m,p,q,r,s),path(m,r,s,p,q),path(m,p,s,r,q),path(m,r,q,p,s)]
        assert len({x for x,z in out})==1
        z=[z for x,z in out]
        assert z[0]==z[1]==-z[2]==-z[3]
        if e[q]==e[s] or e[p]==e[r]:vanishing+=1
        else:n+=1
assert n==8304
print('exact Fourier 36 transfer roots all PASS; structural signed four CAR paths checked at fixed occupation for every momentum-conserving disjoint pair tuple',alltuples,'nonzero motif tuples',n,'energy-degenerate vanish',vanishing)
