from fractions import Fraction as F
from itertools import product
from collections import Counter
from functools import lru_cache
from pathlib import Path
import json,hashlib,tarfile,math
P=Path('qmbl_heg_spin_tdl_clean');archive=Path('qmbl_heg_spin_tdl.tar.gz')
assert hashlib.sha256(archive.read_bytes()).hexdigest()=='09ff3838f1742def303279b9217e261e2f4fa20141d85fdae244e9eba045d8dd'
with tarfile.open(archive)as T:
 def get(n):return T.extractfile(n).read()
 for line in get('SHA256SUMS').decode().splitlines():
  h,n=line.split(maxsplit=1);n=n.strip().removeprefix('./');assert hashlib.sha256(get(n)).hexdigest()==h and hashlib.sha256((P/n).read_bytes()).hexdigest()==h
print('frozen archive manifest and local copy PASS')
# Separate exact alternating arctan bounds with more terms, interval arithmetic.
def atan(d,N):
 x=sum(F((-1)**i,(2*i+1)*d**(2*i+1))for i in range(N));y=x+F((-1)**N,(2*N+1)*d**(2*N+1));return min(x,y),max(x,y)
a,b=atan(5,40);c,d=atan(239,20);pl=16*a-4*d;ph=16*b-4*c
def cube(x):
 T=10**18;l,h=0,T
 while F(h,T)**3<=x:h*=2
 while h-l>1:
  m=(l+h)//2
  if F(m,T)**3<=x:l=m
  else:h=m
 return F(l,T),F(h,T)
kl=cube(9*pl/4)[0];kh=cube(9*ph/4)[1];Tl=F(3,10)*kl**2;Th=F(3,10)*kh**2;Xl=3*kl/(4*ph)
assert F(9,5)*(F(9,10)-Xl)/Tl<F(18,25)
assert F(9,5)*(Th-Xl-F(10023,20000))/Tl<F(6,25)
U1=F(61619,100000)
def kin(p):return Tl*(cube(1+p)[0]**5+cube(1-p)[0]**5)/2
def upper(r):return min(Th-r*Xl,r*U1+(1-r)*Tl if r>=1 else U1+F(9,10)*(1-r))
d=json.load(open(P/'car/spin_integrals.json'));m=list(map(F,d['mu_grid']));loss=list(map(F,d['loss_upper']));w=json.load(open(P/'car/ballmix_rational_candidate.json'));m0=F(w['mu_bare'])-F(w['Cself_exact']);z=json.loads((P/'car/spin.log').read_text().splitlines()[-1])
assert d['base_lower']==str(F.from_float(z['lower_endpoint'])) and F(d['base_lower'])>=F(10023,20000)
pen={a:b for a,b in zip(m,loss)};pen[m0]=F.from_float(z['loss_upper']);n=F(d['n_lower']);CH=F(d['CH_upper']);Cb=F(d['Cback_exact'])
assert n>0 and CH>0 and all(x>=0 for x in pen.values())
def car(p,pair):
 a,b=map(F,pair);assert a>=b and a in pen and b in pen
 return ((1+p)*a+(1-p)*b)/2-(pen[a]+pen[b]+2*CH)/n-Cb
thermo=json.load(open(P/'thermodynamic_results.json'));c0=car(F(0),(m0,m0));assert c0>=F(10023,20000)
wins=0
for row in thermo['rows']:
 r=F(row['rs'])
 for typ in ('base','CAR'):
  x=row[typ];p=x['excluded_p_at_or_above']
  if p is None:continue
  p=F(p);t=kin(p);L=t-F(9,10)*r;pair=x['mu_pair']
  if pair is not None:
   c=car(p,pair);L=max(L,r*c+(1-r)*t if r<=1 else c-F(9,10)*(r-1))
  gap=(L-upper(r))/r**2
  assert gap>0 and F(x['strict_gap'])>0
  if typ=='CAR':wins+=1
  print('strict independent thermo',r,typ,p,float(gap))
R=(kin(F(1))-Tl)/(U1-Tl+F(9,10));assert R>F('1.57827') and R<F('1.57828')
print('thermo',wins,'strict CAR-enhanced thresholds, saturated r<1.57827',float(R),'PASS')
# Independent cubic Madelung upper via slightly larger cube and elementary exp/erfc bounds.
assert sum(pl**j/math.factorial(j)for j in range(24))>23
q=F(1,23);v=F(-3)
for x,y,z in product(range(-4,5),repeat=3):
 s=x*x+y*y+z*z
 if s:
  v+=q**s/(pl*s)*(2-F(1,2)/(ph*s)+F(3,4)/(pl*pl*s*s))
# |m|>=5 tail m²>=25+11(m-5), 1D whole theta bound. Two real/reciprocal sums, 3 dims, ±.
v+=12*q**25/(pl*(1-q**11))*(1+2*q/(1-q**3))**2
assert v<F(-283,100)
print('Madelung independent strict upper',float(v),'< -2.83')
@lru_cache(None)
def shell_info(N):
 n=N//2;d=Counter(i*i for i in range(-9,10));shells=Counter()
 for a,x in d.items():
  for b,y in d.items():
   for c,z in d.items():shells[a+b+c]+=x*y*z
 sq=[s for s in sorted(shells)for _ in range(shells[s])];assert sq[N-1]<100
 occ=[x for x in product(range(-9,10),repeat=3)if sum(y*y for y in x)<=sq[n-1]];assert len(occ)==n
 dif=Counter()
 for a in occ:
  for b in occ:
   if a!=b:dif[sum((x-y)**2 for x,y in zip(a,b))]+=1
 assert sum(dif.values())==n*(n-1)
 ex=sum(F(k,s)for s,k in dif.items());K0=2*sum(sq[:n])
 gaps=[sum(sq[:n+s])+sum(sq[:n-s])-K0 for s in range(1,n+1)]
 assert all(a<=b for a,b in zip(gaps,gaps[1:]))
 return ex,K0,gaps
man={x['id']:x for x in json.load(open(P/'finite_source_manifest.json'))}
rows=json.load(open(P/'finite_results.json'));assert len(rows)==34
cnt=0
for row in rows:
 id=row['id'];r=F(row['rs']);N=row['N'];n=N//2;src=man[id];raw=(P/'finite_source'/src['file']).read_bytes();sha=hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()
 assert sha==src['sha']==src['current']==row['sha'];meta=json.loads(raw,parse_float=F);p=meta['params']
 assert meta['model']=='HEG3D'and meta['lattice']=='sc'and meta['boundary']=='P'and meta['n_sites']==N and p=={'N_up':n,'N_dn':n,'rs':r,'twist':'Gamma'}
 ex,K,gaps=shell_info(N);assert ex==F(row['exchange_sum'])and K==row['K0shell']
 Lh=cube(4*ph*N/3)[1];Ll=cube(4*pl*N/3)[0]
 coef=F(283,200)/Lh+ex/(N*ph*Lh)
 hf=2*ph**2*K/(N*(Ll*r)**2)-coef/r
 # independent lower of difference before subtraction
 g=[2*pl**2*k/(N*(Lh*r)**2)+(coef-F(9,10))/r for k in gaps]
 excl=[s for s,x in enumerate(g,1)if x>0];mx=max([0]+[s for s,x in enumerate(g,1)if x<=0]);assert excl==list(range(mx+1,n+1))
 assert mx<=row['max_allowed_S'] and F(row['max_allowed_p'])==F(row['max_allowed_S'],n)
 if row['excluded']:
  s=row['max_allowed_S']+1;assert g[s-1]>0 and F(row['min_excluded_gap'])>0;cnt+=1
 print('finite exact',id,'max spin',mx,'registered',row['max_allowed_S'],'strict gap',float(g[mx])if mx<n else None)
assert cnt==9
print('34 finite exact shell/exchange/pins comparisons PASS, 9 strict exclusions')
