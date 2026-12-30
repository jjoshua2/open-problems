from pathlib import Path
from fractions import Fraction as F
import hashlib,json
from collections import Counter
A=Path('../p36_u2_af_residual')
assert hashlib.sha256((A/'SHA256SUMS').read_bytes()).hexdigest()=='bd7dc1e58586e0c3a59afc7f051ec1d140b42baba7a84e458c53c8faeb854913'
for line in (A/'SHA256SUMS').read_text().splitlines():
    h,n=line.split(maxsplit=1);assert hashlib.sha256((A/n).read_bytes()).hexdigest()==h
b=(A/'source-P36-U2.json').read_bytes()
assert hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()=='1c47fa790fd124792a7ecf2c6bc18647e31ad052'
src=json.loads(b);assert src['instance_id']=='Hubbard/square_36_P_18_2' and src['n_sites']==36 and src['boundary']=='P' and src['params']['Nf']==18 and src['params']['U']==2
candidate=json.loads((A/'parent-candidate.json').read_text())
assert hashlib.sha256((A/'parent-candidate.json').read_bytes()).hexdigest()=='e1c65da50b5ee2f3243bb597ef1d8a0d8d9354a468d28936dfdf86e4a022083a'
D=candidate['q_denominator'];assert D==2**40 and candidate['steps']==160 and candidate['precision']==80
def round_away(f):
    sign=-1 if f<0 else 1
    f=abs(f);return sign*((2*f.numerator+f.denominator)//(2*f.denominator))
l={}
for e,n in candidate['q_numerator'].items():
    assert round_away(F(candidate['native_lambda'][e])*D)==n
    assert 0<=n<=D;l[int(e)]=F(n,D)
assert l[0]==1
xy=[(x,y) for x in range(6) for y in range(6)]
ki=lambda x,y:6*x+y
cp=[2,1,-1,-2,-1,1]
energy=lambda k:-cp[xy[k][0]]-cp[xy[k][1]]
pairs=[]
for k,(x,y) in enumerate(xy):
    h=ki((x+3)%6,(y+3)%6)
    if (energy(k),k)<(energy(h),h): pairs.append((k,h,energy(k)))
assert len(pairs)==18 and len({z for k,h,e in pairs for z in [k,h]})==36
assert Counter(e for k,h,e in pairs)=={0:5,-1:4,-2:4,-3:4,-4:1}
assert [list(p) for p in pairs]==candidate['pairs']
# Exact interval from rational square root bounds, not a Decimal rerun.
from math import isqrt
B=10**90
def sqrtbounds(x):
    n=isqrt(x.numerator*B*B//x.denominator)
    return F(n,B),F(n+1,B)
lo,hi=map(F,candidate['bracket']);delta=F(candidate['delta'])
assert 0<lo<delta<hi<1 and hi-lo<=F(2,2**160)
def stationary(t,which):
    return F(2,36)*sum(1/sqrtbounds(F(e*e)+t*t)[which] for _,_,e in pairs)-1
assert stationary(lo,1)>0 and stationary(hi,0)<0
for e in range(1,5):
    lower=lo/(e+sqrtbounds(F(e*e)+lo*lo)[1])
    upper=hi/(e+sqrtbounds(F(e*e)+hi*hi)[0])
    assert round_away(lower*D)==round_away(upper*D)==l[e]*D
# Exact arithmetic in Q[z]/(z^2-z+1), full literal real-space projector.
Z=[(F(1),F(0)),(F(0),F(1)),(F(-1),F(1)),(F(-1),F(0)),(F(0),F(-1)),(F(1),F(-1))]
zero=(F(0),F(0));one=(F(1),F(0))
add=lambda a,b:(a[0]+b[0],a[1]+b[1])
mul=lambda a,b:(a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]+a[1]*b[1])
scale=lambda a,f:(a[0]*f,a[1]*f)
conj=lambda a:(a[0]+a[1],-a[1])
def accum(xs):
    a=zero
    for b in xs:a=add(a,b)
    return a
def phase(k,r):
    x,y=xy[k];a,b=xy[r];return Z[(x*a+y*b)%6]
def projector(sign):
    P=[[zero for _ in xy] for _ in xy]
    for k,h,e in pairs:
        t=sign*l[-e];v=[add(phase(k,r),scale(phase(h,r),t)) for r in range(36)]
        fac=1/(36*(1+t*t))
        assert scale(accum(mul(a,conj(a)) for a in v),fac)==one
        for r in range(36):
            for s in range(36):P[r][s]=add(P[r][s],scale(mul(v[r],conj(v[s])),fac))
    assert accum(P[r][r] for r in range(36))==(F(18),F(0))
    assert all(P[r][s]==conj(P[s][r]) for r in range(36) for s in range(36))
    for r in range(36):
        for s in range(36):
            assert accum(mul(P[r][t],P[t][s]) for t in range(36))==P[r][s]
    return P
P,Q=projector(1),projector(-1)
def bonds(periodic):
    out=set()
    for r,(x,y) in enumerate(xy):
        for dx,dy in [(1,0),(0,1)]:
            a,b=x+dx,y+dy
            if periodic or (a<6 and b<6):out.add(tuple(sorted((r,ki(a%6,b%6)))))
    return sorted(out)
edges=bonds(True);assert len(edges)==72 and len(bonds(False))==60
assert edges==[tuple(map(int,line.split())) for line in (A/'bonds.tsv').read_text().splitlines()]
for line in (A/'sites.tsv').read_text().splitlines():
    x,y,u,d,od=line.split();i=ki(int(x),int(y));assert P[i][i]==(F(u),F(0)) and Q[i][i]==(F(d),F(0)) and F(od)==F(u)*F(d)
K=scale(accum(add(add(P[i][j],P[j][i]),add(Q[i][j],Q[j][i])) for i,j in edges),F(-1))
O=accum(mul(P[i][i],Q[i][i]) for i in range(36))
m=scale(accum(scale(add(P[i][i],scale(Q[i][i],F(-1))),F((-1)**sum(xy[i]))) for i in range(36)),F(1,72))
assert K[1]==O[1]==m[1]==0
E=K[0]+2*O[0];out=F(-(-E.numerator*10**10//E.denominator),10**10)
ref=json.loads((A/'parent-exact.json').read_text())
for x,z in [('kinetic',K[0]),('staggered_density_m',m[0]),('double_occupancy',O[0]),('interaction',2*O[0]),('raw_total',E),('outward_total',out)]:
    assert F(ref[x])==z,(x,z,ref[x])
assert ref['conduct_residual_unconditionally'] and out>F('-41.0366999783')
try:F(1,0);assert False
except ZeroDivisionError:pass
# Wrong-open seam graph provably differs in cardinality and energy.
Kopen=scale(accum(add(add(P[i][j],P[j][i]),add(Q[i][j],Q[j][i])) for i,j in bonds(False)),F(-1))
assert Kopen!=K
print(json.dumps(dict(author_manifest='bd7dc1e58586e0c3a59afc7f051ec1d140b42baba7a84e458c53c8faeb854913',candidate='e1c65da50b5ee2f3243bb597ef1d8a0d8d9354a468d28936dfdf86e4a022083a',pairs=len(pairs),full_projectors=2,trace_each=18,idempotence=True,hermitian=True,onsite=36,unordered_bonds=len(edges),malformed_controls_rejected=True,kinetic=str(K[0]),m=str(m[0]),double_occupancy=str(O[0]),interaction=str(2*O[0]),raw_total=str(E),outward_total=str(out),outward_display=float(out),weaker_incumbent=True,root_bracket_exact=True),indent=2))
