from pathlib import Path
TOY_JSON=Path("toy_results.json").read_text()
PREDICTOR=Path("hh_predictor.py").read_text()
HH_JSON=Path("hh_source.json").read_text()
exec(Path("seam_response_v2.py").read_text())

from fractions import Fraction as F
from itertools import combinations,product
from random import Random
import json, ast
from collections import Counter
def dot(a,b):return sum(x*b.get(i,0)for i,x in a.items())
def add(*terms):
    c=Counter()
    for u,k in terms:
        for s,x in u.items():c[s]+=k*x
    return {s:x for s,x in c.items()if x}
def move(v,edges):
    d=Counter()
    for S,a in v.items():
        for i,j,k in edges:
            if (i in S)==(j in S):continue
            p,q=(i,j)if i in S else(j,i);T=tuple(sorted((set(S)-{p})|{q}))
            d[T]+=a*k*(-1)**sum(min(i,j)<r<max(i,j)for r in S)
    return {s:x for s,x in d.items()if x}
def matrix(v,E=None):
    N=2**n
    return [[str(F(dot(u,w if E is None else move(w,E)),N)) for w in v]for u in v]
def decomposition(n,outer):
    h=[(2*i,2*i+1,-1)for i in range(n)]
    psi={tuple(2*i+x for i,x in enumerate(s)):1 for s in product(range(2),repeat=n)}
    return h,psi,[move(psi,[e])for e in outer]
def energy(v,E):return F(dot(v,move(v,E)),dot(v,v))
for row in json.loads(TOY_JSON)["fermion"]:
    n=row["n"];E=[(2*i+1,2*i+2,-1)for i in range(n-1)]
    if row["periodic"] is not None:E.append((2*n-1,0,row["periodic"]))
    h,psi,v=decomposition(n,E)
    assert matrix(v)==row["G"] and matrix(v,h)==row["H0"] and matrix(v,E)==row["seam"]
    assert energy(add((psi,1),*((w,F(-1,4))for w in v)),h+E)==F(row["linear"])
    s=row["single"];N=2**n
    assert (F(dot(psi,move(psi,h+E)),N),F(dot(v[0],v[0]),N),F(dot(psi,move(v[0],h+E)),N),F(dot(v[0],move(v[0],h+E)),N))==tuple(F(s[k])for k in ("E0","A","B","Q"))
    if "double_overlap"in row:
        a,b=move(v[0],[E[2]]),move(v[1],[E[3]])
        assert F(dot(a,b),N)==F(row["double_overlap"])
        assert F(dot(a,move(b,h+E)),N)==F(row["double_H"])
        assert matrix(v+[a,b],h+E)==row["linear_double_cross"]
    if "matching_U"in row:
        a=move(v[0],[E[2]])
        p=add((psi,1),(v[0],F(-1,2)),(v[2],F(-1,2)),(a,F(1,4)))
        assert dot(p,move(p,[e for k,e in enumerate(E)if k not in (0,2)]))==0
        assert energy(p,h+E)==F(row["matching_U"])
print("all9 literal wedge CAR alternate rows PASS")
# New heldout star with parallel physical seams (not in original chain/ring tests).
n=4
E=[(1,2,-1),(0,4,-1),(1,6,-1)]
h,psi,v=decomposition(n,E);assert matrix(v)==[[str(F(1,2))if i==j else'0'for j in range(3)]for i in range(3)]
assert all(F(x)==0 for row in matrix(v,E)for x in row)
trial=add((psi,1),*((w,F(-1,4))for w in v));assert energy(trial,h+E)==F(-158,35)
# one extra parallel seam between first two blocks, same nonzero signature;
# it interferes destructively even though star edges elsewhere are orthogonal.
E2=E+[(0,3,-1)]
h,psi,v=decomposition(n,E2);G=matrix(v)
assert F(G[0][3])==-F(1,2) and not add((v[0],1),(v[3],1))
print("heldout star",matrix(v),energy(trial,h+E),"parallel cancellation PASS")
# Independent spectral invariant checks over exact randomized interval boxes.
rng=Random(42)
for j in range(1000):
    A=F(rng.randrange(1,40),rng.randrange(1,20))
    I=[sorted([F(rng.randrange(-100,101),rng.randrange(1,25))for z in range(2)])for y in range(3)]
    l,u=bracket(I[0],A,I[1],I[2])
    for E,B,Q in product(*[([a,b,(a+b)/2]+([0]if a<=0<=b else[]))for a,b in I]):
        # l is below min iff H-lG PSD. u is above min iff H-uG not positive definite.
        assert E-l>=0 and Q-A*l>=0 and (E-l)*(Q-A*l)-B*B>=0
        assert E-u<=0 or (E-u)*(Q-A*u)-B*B<=0
        for ep in (F(-3,7),F(0),F(7,13)):
            assert trial_from_intervals(I[0],A,I[1],I[2],ep)>= (E+2*ep*B+ep*ep*Q)/(1+A*ep*ep)
print("1000 independent interval boxes / all corners + mid/zero, directed PSD tests PASS")
# Source binding to prior exact E0hi, E2hi, K2, epsilon and old upper.
tree=ast.parse(PREDICTOR);src=json.loads(HH_JSON)["pairs"]
pjson=[n.args[0].value for n in ast.walk(tree)if isinstance(n,ast.Call)and isinstance(n.func,ast.Attribute)and n.func.attr=="loads"][0]
for a,b in zip(json.loads(pjson),src):
    assert (a["L1"],a["L2"])==(b["L1"],b["L2"])
    for x,y in [("A","K2"),("E0","E0hi"),("Q","E2hi"),("eps","epsilon"),("oldU","upper_total")]:assert F(a[x])==F(b[y])
print("HH two exact predictor source rows PASS (upper-endpoint model only)")
assert signature_can_couple([(4,)],[(0,),(1,)],iter([(3,)]))
assert product_signatures([iter([(1,),(2,)]),iter([(3,),(4,)])],(0,))=={(4,),(5,),(6,)}
assert trial_from_intervals([1,2],0,[-1,1],[-2,2],F(1,2))==2
print("v2 iterator and null interval controls PASS")

# Independent spin test via raw dot = 2 swap - identity in tensor basis tuples.
def spin_swap(v,i,j):
    out=Counter()
    for s,c in v.items():
        t=list(s);t[i],t[j]=t[j],t[i];out[tuple(t)]+=2*c;out[s]-=c
    return {s:c for s,c in out.items()if c}
def ssupport(v):return {(sum(s[:2]),sum(s[2:]))for s in v}
singlet={(a,1-a,b,1-b):(-1)**(a+b)for a,b in product(range(2),repeat=2)}
assert spin_swap(singlet,0,1)==add((singlet,-3)) and spin_swap(singlet,2,3)==add((singlet,-3))
v=spin_swap(singlet,1,2);neutral={s:x for s,x in v.items()if sum(s[:2])==1};charged={s:x for s,x in v.items()if sum(s[:2])!=1}
assert (F(dot(neutral,neutral),4),F(dot(charged,charged),4))==(1,2) and dot(singlet,v)==0
pol={(0,0):1};assert spin_swap(pol,0,1)==pol
anti={(1,0):1};w=add((spin_swap(anti,0,1),1),(anti,1))
assert (dot(w,w),dot(anti,spin_swap(w,0,1)),dot(w,spin_swap(w,0,1)))==(4,4,-4)
print("independent spin swap neutral 1/charged 2; polarization and antialigned controls PASS")
