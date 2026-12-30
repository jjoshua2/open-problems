"""Independent exact comparison and certificate verification, no optimizing candidate."""
import json,itertools
from fractions import Fraction as F
from pathlib import Path
import sympy as S
auth=Path('/tmp/ap16_interior_rank34')
p=json.loads(Path('peer-pencil.json').read_text());a=json.loads((auth/'pencil.json').read_text());o=json.loads((auth/'optimization.json').read_text())
# All independent physical data, except author's declared loose bound only, must match.
for k,v in p.items():assert v==a[k],(k,v,a[k])
assert set(a)-set(p)=={'Cbound'}
G=[[int(z) for z in r] for r in p['G']];T=[[int(z) for z in r] for r in p['T']]
assert G==list(map(list,zip(*G))) and T==list(map(list,zip(*T)))
def det(M):
 n=len(M);out=0
 for perm in itertools.permutations(range(n)):
  sign=(-1)**sum(perm[i]>perm[j] for i in range(n) for j in range(i+1,n));term=sign
  for i,j in enumerate(perm):term*=M[i][j]
  out+=term
 return out
def sub(M,ix):return [[M[i][j] for j in ix] for i in ix]
# Inherited exact parent independently reconstructed from old audited N2/M2, seven moments.
old=json.load(open('/tmp/ap16_full_rank6/parent-exact.json'));m=list(map(int,json.load(open('/tmp/ap16_full_rank6/moments.json'))['moments']))
k=-1197;n0=int(old['N'])+2*k*m[0]+k*k*m[1];m0=int(old['M'])+2*k*m[2]+k*k*m[3]
assert m[2]==m[6] and (G[0][0],T[0][0])==(n0,m0)
parent=F(m0,4*n0);assert parent==F('-2189202791455174680123978641379889270064078714394/97061028441682215982255377182620108027485707159')
minors={}
for n in (1,2,3):
 for ix in itertools.combinations(range(3),n):
  z=det(sub(G,ix));assert z>0;minors[str(ix)]=str(z)
assert minors==o['principalMinors']
x=S.Symbol('x')
def rat(x):return S.Rational(x.numerator,x.denominator)
def frac(x):return F(int(S.numer(x)),int(S.denom(x)))
def evalrange(poly,iv):
 # Independent Horner interval with exact rational endpoints.
 l=h=F(0)
 for c in poly.all_coeffs():
  cand=[a*b for a in (l,h) for b in iv];f=frac(c);l=min(cand)+f;h=max(cand)+f
 return l,h
def nearest(a):
 z=abs(a);q,r=divmod(z.numerator,z.denominator)
 if 2*r>=z.denominator:q+=1
 return q if a>=0 else -q
def verify(name,ix):
 z=o[name];n=len(ix);M=[[T[i][j]-x*G[i][j] for j in ix] for i in ix]
 poly=S.Poly(S.expand(det(M)),x,domain=S.QQ)
 assert list(map(str,poly.all_coeffs()))==z['polynomial']
 # Adjugate column0 entry j = (-1)^j determinant of minor deleting row0/columnj.
 adj=[]
 for j in range(n):
  A=[[M[r][c] for c in range(n) if c!=j] for r in range(1,n)]
  adj.append(S.Poly(S.expand((-1)**j*det(A)),x,domain=S.QQ))
 assert list(map(str,adj[0].all_coeffs()))==z['adjugateDen']
 assert [list(map(str,p.all_coeffs())) for p in adj[1:]]==z['adjugateNum']
 lo,hi=map(F,z['rootInterval']);L,H=rat(lo),rat(hi)
 assert lo<=hi and z['bisections']<=256
 # Exact Sturm check: all roots real and simple at the smallest root; no smaller root.
 assert poly.count_roots(-S.oo,S.oo)==n
 assert poly.eval(L)!=0 and poly.eval(H)!=0 and poly.count_roots(-S.oo,L)==0 and poly.count_roots(L,H)==1
 assert poly.gcd(poly.diff()).count_roots(L,H)==0
 den=evalrange(adj[0],(lo,hi));assert den[0]*den[1]>0
 a=[1,0,0];interval=[]
 for i,num in zip(ix[1:],adj[1:]):
  m=evalrange(num,(lo,hi));v=[u/w for u in m for w in den];r=(min(v),max(v));assert nearest(r[0])==nearest(r[1])
  a[i]=nearest(r[0]);interval.append(list(map(str,r)))
 assert all(-16384<=v<=16384 for v in a)
 assert a==z['coeff'] and interval==z['ratioIntervals'] and list(map(str,den))==z['denInterval']
 N=sum(a[i]*G[i][j]*a[j] for i in range(3) for j in range(3));M=sum(a[i]*T[i][j]*a[j] for i in range(3) for j in range(3));assert N>0
 E=F(M,4*N);floor=(E.numerator*10**12)//E.denominator;ceil=-((-E.numerator*10**12)//E.denominator)
 assert (str(N),str(M),str(E),floor,ceil,str(parent-E),-22554910313674-ceil)==(z['N'],z['M'],z['E'],z['floorTicks'],z['upperTicks'],z['gainExact'],z['directedGainTicks'])
 return {'coeff':a,'root':list(map(str,(lo,hi))),'ratios':interval,'N':str(N),'M':str(M),'E':str(E),'upperTicks':ceil,'gainExact':str(parent-E),'directedGainTicks':-22554910313674-ceil}
res={name:verify(name,ix) for name,ix in [('joint',[0,1,2]),('rank3',[0,1]),('rank4',[0,2])]}
E=F(res['joint']['E']);gate=parent-E>=F(5,1000) and res['joint']['upperTicks']<=-22559910313674
adv=min(F(res['rank3']['E']),F(res['rank4']['E']))-E
assert gate==o['gate'] and str(adv)==o['jointAdvantageExact'] and o['status']==('pass' if gate else 'material-nonwin')
res.update(parentE=str(parent),gate=gate,jointAdvantageExact=str(adv),status='INDEPENDENT_FULL_PASS',scientific_gate='PASS' if gate else 'MATERIAL_NONWIN')
Path('peer-result.json').write_text(json.dumps(res,indent=2)+'\n'); print(json.dumps(res,indent=2))
