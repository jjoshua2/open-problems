from fractions import Fraction as F
from itertools import product,combinations
from collections import Counter,defaultdict
from math import factorial,isqrt
from functools import lru_cache
import ast,base64,gzip,json,hashlib,csv,sympy as sp
from pathlib import Path
assert __debug__
def decode(p):
 z=base64.b64decode(Path(p).read_text().split()[-1]);return json.loads(gzip.decompress(z)),hashlib.sha256(z).hexdigest()
I,hI=decode('luoout.txt');FNL,hF=decode('luofinal.txt')
assert hI=='917640a99691e8258eee7ad59e7b20e36cd0b182e1ab2473cbf9b927fc11fca8' and hF=='309d2ed07a99c63679fca475203f8aa67f3d5308fdb52124958621be595446b8'
for file,expected in [('fresh_luofinite.log',I),('fresh_luocaps.log',FNL)]:
 line=Path(file).read_text().split('RESULTGZIP ')[1].split();raw=base64.b64decode(line[1]);assert hashlib.sha256(raw).hexdigest()==line[0]and json.loads(gzip.decompress(raw))==expected
raw=json.load(open('independent_metadata.json'));assert not raw['errors'] and len(raw['rows'])==249
meta={r['id']:r for r in raw['rows']}
listing=json.load(open('source_listing.json'));assert listing['pin']==listing['current'] and len(listing['pin'])==249
assert {r['sha']for r in listing['pin']}=={r['sha']for r in meta.values()}
anc={r[0]:F(r[1])for r in csv.reader(open('luoanchors.txt'))};cur={r[0]:F(r[1])for r in csv.reader(open('current_3d.csv'))};assert anc==cur and len(anc)==249
# Exact predecessor data from independent archived proof results, compare embedded INPUT byte content.
a=ast.parse(Path('luocaps.py').read_text());out={}
for s in a.body:
 if isinstance(s,ast.Assign)and isinstance(s.targets[0],ast.Name)and s.targets[0].id in ('CL','LO','I'):out[s.targets[0].id]=json.loads(gzip.decompress(base64.b64decode(ast.literal_eval(s.value.args[0]))))
CL,hCL=decode('prior_cluster_out.txt');LO,hLO=decode('prior_local_out.txt');assert CL==out['CL']and LO==out['LO']and I==out['I']
assert hCL=='6b78f087405e861c37a712c2008a1668eff22df079a77c1c46fa2579a7c4b05f' and hLO=='1f6401beb6a015c7851ae58ffeffdc4ba1f1c3afe797bc74040ec340eb82110c'
# Rational pi bracket from Machin with different lengths; fixed point exp positive inverse series and range halving.
def at(x,n):return sum((-1)**i*x**(2*i+1)/(2*i+1)for i in range(n))
pl=16*at(F(1,5),48)-4*at(F(1,239),49);ph=16*at(F(1,5),49)-4*at(F(1,239),48)
S=10**32
def up(x,s=S):return F(-((-x.numerator*s)//x.denominator),s)
def low(x,s=S):return F(x.numerator*s//x.denominator,s)
def root(x,p,s=S):
 a,b=0,1
 while F(b,s)**p<=x:b*=2
 while b-a>1:
  m=(a+b)//2
  if F(m,s)**p<=x:a=m
  else:b=m
 return F(a,s),F(b,s)
def exp_upper(x):
 k=0
 while x>1:x/=2;k+=1
 a=up(1/sum(x**j/factorial(j)for j in range(24)))
 for _ in range(k):a=up(a*a)
 return a
def erfc_over_r(q):
 # erfc(sqrt(pi*q))/sqrt q, use 5-term integration by parts for large q, more conservative all signs.
 z=pl*q;zh=ph*q;ee=exp_upper(z)
 asym=ee/(pl*q)*(1-1/(2*zh)+F(3,4)/z**2-F(15,8)/zh**3+F(105,16)/z**4)
 if q<=4:
  ss=sum((-1)**k*(ph if k%2 else pl)**k*q**k/(factorial(k)*(2*k+1))for k in range(122))
  return min(asym,1/root(q,2)[0]-2*ss)
 return asym
# Primitive reciprocal bases determinant2(BCC),4(FCC), rectangular scaled axes.
B0={'sc':sp.eye(3),'bcc':sp.Matrix([[1,1,0],[1,0,1],[0,1,1]]),'fcc':sp.Matrix([[1,1,-1],[1,-1,1],[-1,1,1]]),'rect-3x3x2':sp.diag(sp.Rational(1,3),sp.Rational(1,3),sp.Rational(1,2))}
@lru_cache(None)
def basis(g,rec):
 B=B0[g] if rec else B0[g].inv().T
 return [[F(B[i,j])for j in range(3)]for i in range(3)]
def vec(B,k):return tuple(sum(r[i]*k[i]for i in range(3))for r in B)
def norm(v):return sum(x*x for x in v)
V0={g:F(1,abs(B.det()))for g,B in B0.items()}
assert V0=={'sc':F(1),'bcc':F(1,2),'fcc':F(1,4),'rect-3x3x2':F(18)}
@lru_cache(None)
def shell(g,rec):
 B=basis(g,rec);I=sp.Matrix(B).inv();m=max(int(sum(abs(v)for v in I.row(i))*4+1)for i in range(3))
 a=Counter()
 for k in product(range(-m,m+1),repeat=3):
  if not any(k):continue
  v=vec(B,k);d=norm(v)
  if d<=16:a[d]+=1
 return a
@lru_cache(None)
def mad_upper(g):
 # Exact all vectors with norm<=4 from primitive bases. Beyond them within conventional author's box
 # use exp(-16π) times a uniform prefactor <=4 and full-box cardinality. Outside box geometric shell bound.
 M=24 if g=='rect-3x3x2'else 12;q=F(3,4)if M==24 else F(1,2);z=pl/(9 if M==24 else 4)
 assert sum(z**k/factorial(k)for k in range(20))>1/q
 n=M+1;t=q**(2*n+1);tail=4*q**(n*n)*(24*(n*n/(1-t)+2*n*t/(1-t)**2+t*(1+t)/(1-t)**3)+2/(1-t))
 shelltail=8*(2*M+1)**3*exp_upper(16*pl)+2*tail
 e=-1-F(1,2)/V0[g]+sum(c*erfc_over_r(v)/2 for v,c in shell(g,False).items())+sum(c*exp_upper(pl*v)/(2*pl*V0[g]*v)for v,c in shell(g,True).items())+shelltail
 assert e<0
 print('independent primitive Ewald upper',g,float(e),flush=True);return e
@lru_cache(None)
def filling(g,N,nu,nd):
 # Independent reciprocal candidate generation by integer primitive coefficients.
 B=basis(g,True);Bi=sp.Matrix(B).inv();m=14
 # all occupied norms below any omitted vector (Euclidean norm bound from inverse row Cauchy).
 dmin=min(F((m+1)**2)/sum(F(x)**2 for x in Bi.row(i))for i in range(3))
 vv=[vec(B,k)for k in product(range(-m,m+1),repeat=3)];ks=sorted((norm(v),v)for v in vv)
 assert ks[max(nu,nd)-1][0]<dmin
 q=sum(v[0]for v in ks[:nu])+sum(v[0]for v in ks[:nd])
 nlo,nhi=4*pl*N/3,4*ph*N/3
 Llo,Lhi=root(nlo/V0[g],3)[0],root(nhi/V0[g],3)[1]
 kl=2*pl*pl*q/(Lhi*Lhi*N);kh=2*ph*ph*q/(Llo*Llo*N)
 ex=F(0)
 for n in (nu,nd):
  cnt=Counter(norm(tuple(x-y for x,y in zip(a[1],b[1])))for a,b in combinations(ks[:n],2))
  ex+=sum(F(c)/v for v,c in cnt.items())
 c=-mad_upper(g)/Lhi+Llo*Llo*ex/(ph*nhi*N)
 return kl,kh,c
C=F('0.898334805074170');CA=F('0.898347171162827')
groups=defaultdict(list)
for j,L in anc.items():groups[j.rsplit('_',1)[0]].append((F(j.rsplit('_',1)[1]),L,j))
by={r['id']:r for r in I['local']}
win=[]
for r in I['floors']:
 j=r['id'];m=meta[j];g=m['lattice'];N=m['N'];a=m['params'];n,d=a['N_up'],a['N_dn'];rho=F(str(a['rs']))
 assert m['sha']==r['sha'] and m['model']=='HEG3D'and m['boundary']=='P'and a['twist']=='Gamma'and n+d==N
 kl,kh,c=filling(g,N,n,d)
 # Direct floors must be <= independent exact upper C plus independently lower K. Tiny rounding of C conservative;
 # author endpoints floor to 1e-12, verify no unsafe rounding.
 assert F(r['L'])<=kl/rho**2-C/rho and F(r['LA'])<=kl/rho**2-CA/rho
 best,anchor=max([(F(r['L']),None)]+[((s*s*l-(rho-s)*C)/(rho*rho),a)for s,l,a in groups[j.rsplit('_',1)[0]]if s<rho],key=lambda z:z[0])
 assert F(r['chord'])<=best and F(r['prior'])==anc[j]
 if r['win']:
  assert F(r['chord'])>cur[j];win.append(j)
 else:assert F(r['chord'])<=cur[j]
 if j in by:
  row=by[j];chf=F(row['cHF']);assert chf<=c
  # Independently stronger HF exact Rayleigh upper; saved U is upward rounding.
  assert F(row['HF_upper'])>=kh/rho**2-c/rho
  # Chord potential secant based on the same trial. Use independently outward K and c.
  cap=max([c]+[(s*s*l-(kh-rho*c))/(rho-s)for s,l,a in groups[j.rsplit('_',1)[0]]if s<rho])
  assert F(row['c'])<=cap
assert len(win)==5 and len(by)==190
print('all249 primitive reciprocal / Pauli direct and chord, all190 HF/c secants PASS, five strict active gains',win,flush=True)
# Independent recompute cap transfer of new radii and reciprocal windows with exact inherited previous c.
pri={r['id']:r for r in LO['rows']+CL['sc']+CL['bcc']}
def pairD(a,b,w):
 t=b/a;x=abs(1-t);bb=F(6,5)-t*t/2+3*t**3/16-t**5/160;ss=1-t/4;bs=(F(3,4)*(1-x*x)-F(1,8)*(1-x**4)+t)/(2*t)
 return (1/t-w*w*bb-2*w*(1-w)*bs-(1-w)**2*ss)/a
def ball_cost(a,w):return(F(1,2)+w*w/10)/a+(F(1,2)-w/5)*a*a
grid={}
for b in map(F,I['real']):
 grid[b]=[(ball_cost(a,w),pairD(a,b,w))for a in [F(j,100)for j in range(60,201)]if b<2*a for w in [F(0),F(1,4),F(1,2),F(3,4),F(1)]]
assert all(d>0 for G in grid.values()for c,d in G)
def check(r,pre,c):
 gains=0
 for v in r['real']:
  b=F(v['b']);L,A=map(F,I['real'][v['b']])
  old=up(min(2*(k-c)/d for k,d in grid[b]),10**15)
  if pre:old=min(old,*[F(z['cap'])for z in pre.get('caps',[])if F(z['b'])==b]) if any(F(z['b'])==b for z in pre.get('caps',[]))else old
  # Author caps rounding up 1e12; compare actual saved before with same stricter grid.
  old=up(old,10**12)
  assert F(v['before'])==old
  a1=up(2*(C-c)/L,10**12);a2=up(2*(CA-c)/A,10**12)
  after=min(old,a1,a2);assert F(v['LW'])==a1 and F(v['AIRR'])==a2 and F(v['cap'])==after and v['improved']==(after<old)
  gains+=v['improved']
 for v in r['reciprocal']:
  l,a=map(F,I['reciprocal'][v['Q']])
  a1=up(2*(C-c)/l,10**12);a2=up(2*(CA-c)/a,10**12)
  assert F(v['LW'])==a1 and F(v['AIRR'])==a2 and F(v['cap'])==min(a1,a2)
 return gains
n=0
for r in FNL['rows']:
 p=pri.get(r['id']);c=F(by[r['id']]['c'])
 if p:assert p['sha']==r['sha'];c=max(c,F(p['c']))
 c=low(c,10**12);assert F(r['c'])==c;n+=check(r,p,c)
pretdl={r['rs']:r for r in CL['tdl']};pretdl['infty']={'rs':'infty','c':'895929255149/1000000000000'}
t=0
for r in FNL['tdl']:
 p=pretdl[r['rs']];c=low(F(p['c']),10**12);assert F(r['c'])==c;t+=check(r,p,c)
assert n==218 and t==22
print('all exact previous cap dependencies, finite190 and TDL11 total local improvements 218/22, reciprocal new, PASS',flush=True)
