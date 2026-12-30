from fractions import Fraction as F
import itertools,json
import sympy as sp
p=json.load(open('pencil.json'));G=[[int(x) for x in y] for y in p['G']];T=[[int(x) for x in y] for y in p['T']]
assert G==list(map(list,zip(*G))) and T==list(map(list,zip(*T)))
g=sp.Matrix(G);t=sp.Matrix(T)
minors={}
for n in range(1,4):
    for ix in itertools.combinations(range(3),n):
        d=int(g.extract(ix,ix).det());assert d>0;minors[str(ix)]=str(d)
parent=F(T[0][0],4*G[0][0]);assert parent==F(json.load(open('parent-exact.json'))['E'])
def f(r):return F(int(sp.numer(r)),int(sp.denom(r)))
def nearest(v):
    return (1 if v>=0 else -1)*((2*abs(v.numerator)+v.denominator)//(2*v.denominator))
def prod(A,B):
    v=[x*y for x in A for y in B];return min(v),max(v)
def evalint(poly,iv):
    val=(F(0),F(0))
    for co in poly.all_coeffs():
        a,b=prod(val,iv);c=f(co);val=a+c,b+c
    return val
def ratioint(a,b):
    if b[0]<=0<=b[1]:return None
    z=[x/y for x in a for y in b];return min(z),max(z)
def outward(e):
    return -((-e.numerator*10**12)//e.denominator)
x=sp.Symbol('lambda')
def choose(ix):
    Gs=g.extract(ix,ix);Ts=t.extract(ix,ix);P=Ts-x*Gs
    poly=sp.Poly(P.det(),x,domain=sp.QQ)
    adj=P.adjugate();den=sp.Poly(adj[0,0],x,domain=sp.QQ);num=[sp.Poly(adj[j,0],x,domain=sp.QQ) for j in range(1,len(ix))]
    roots=poly.intervals();assert len(roots)>=1 and sum(m for _,m in roots)==len(ix), 'non-real root count'
    (lo,hi),multi=roots[0];assert multi==1,'lowest root multiple'
    lo,hi=f(lo),f(hi)
    start=(str(lo),str(hi));intervals=None;coeff=None
    for j in range(257):
        iv=(lo,hi);db=evalint(den,iv);rb=[ratioint(evalint(q,iv),db) for q in num]
        if all(r is not None and nearest(r[0])==nearest(r[1]) for r in rb):
            coeff=[nearest(r[0]) for r in rb];intervals=rb;break
        if j==256 or lo==hi:break
        mid=(lo+hi)/2;sv=sp.Rational(mid.numerator,mid.denominator)
        if poly.eval(sv)==0:lo=hi=mid
        else:
            l=sp.Rational(lo.numerator,lo.denominator)
            # Endpoints from exact isolator may be roots only when singleton; otherwise one interior root.
            if poly.count_roots(l,sv):hi=mid
            else:lo=mid
    if coeff is None:raise RuntimeError('unresolved rounding/root normalization after fixed 256 bisections')
    assert all(-16384<=k<=16384 for k in coeff),'rounded coefficient out of fixed range'
    a=[0,0,0];a[0]=1
    for k,i in zip(coeff,ix[1:]):a[i]=k
    n=sum(a[i]*G[i][j]*a[j] for i in range(3) for j in range(3));m=sum(a[i]*T[i][j]*a[j] for i in range(3) for j in range(3));assert n>0
    e=F(m,4*n);up=outward(e);down=(e.numerator*10**12)//e.denominator
    return dict(indices=ix,coeff=a,rootStart=start,rootInterval=[str(lo),str(hi)],bisections=j,ratioIntervals=[[str(z) for z in r] for r in intervals],denInterval=[str(z) for z in db],polynomial=[str(z) for z in poly.all_coeffs()],adjugateDen=[str(z) for z in den.all_coeffs()],adjugateNum=[[str(z) for z in q.all_coeffs()] for q in num],N=str(n),M=str(m),E=str(e),floorTicks=down,upperTicks=up,gainExact=str(parent-e),directedGainTicks=-22554910313674-up)
res={'principalMinors':minors}
try:
    for k,ix in [('joint',[0,1,2]),('rank3',[0,1]),('rank4',[0,2])]:res[k]=choose(ix)
    e=F(res['joint']['E']);u=res['joint']['upperTicks'];res['gate']=bool(parent-e>=F(5,1000) and u<=-22559910313674)
    res['jointAdvantageExact']=str(min(F(res['rank3']['E']),F(res['rank4']['E']))-e)
    res['status']='pass' if res['gate'] else 'material-nonwin'
except (AssertionError,RuntimeError) as ex:
    res['status']='coefficient-guard-nonwin';res['reason']=str(ex)
json.dump(res,open('optimization.json','w'),indent=2)
print(json.dumps(res,indent=2))
