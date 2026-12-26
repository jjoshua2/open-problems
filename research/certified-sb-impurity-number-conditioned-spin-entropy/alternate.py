from fractions import Fraction as F
from itertools import combinations,product
from math import isqrt,prod,ceil
from collections import Counter,deque
import ast,json,re
s=ast.parse(open('source_upper.py').read());data=None
for x in s.body:
 if isinstance(x,ast.Assign)and any(isinstance(t,ast.Name)and t.id=='DATA'for t in x.targets):
  data=json.loads(ast.literal_eval(x.value.args[0]))
assert data and len(data)==4
raw=json.load(open('pf_rows.json'));rows=json.load(open('source_component_rows.json'));first3=json.load(open('first3.json'));Nall=[(5,5),(5,5),(4,4),(6,5)]
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def krylov(spin):
 e,b=spin;n=len(b)+1
 K=[[F(0)]*n for _ in range(n)];K[0][0]=F(e)
 for i,(eps,v,w) in enumerate(b,1):
  assert w==0 and v!=0;K[i][i]=F(eps);K[0][i]=K[i][0]=F(v)
 assert len({F(y[0])for y in b})==n-1
 def mv(x):return [dot(r,x)for r in K]
 # Independent full modified Gram-Schmidt of Krylov power vectors, not three-term residual recurrence.
 Q=[];norm=[];v=[F(1)]+[F(0)]*(n-1)
 for k in range(n):
  w=v[:];v=mv(v)
  for u,d in zip(Q,norm):
   c=dot(u,w)/d;w=[t-c*z for t,z in zip(w,u)]
  d=dot(w,w);assert d>0 and all(dot(w,u)==0 for u in Q);Q.append(w);norm.append(d)
 H=[[dot(u,mv(v))for v in Q]for u in Q]
 assert all(H[i][j]==0 for i in range(n)for j in range(n)if abs(i-j)>1)
 a=[H[i][i]/norm[i]for i in range(n)]
 b=[H[i][i+1]**2/(norm[i]*norm[i+1])for i in range(n-1)]
 assert all(x>0 for x in b)
 return a,b
def car(x,i,j):
 # direct source occupied/dest vacant and prefix parity product.
 assert (x>>i)&1 and not (x>>j)&1
 a=(-1)**((x&((1<<i)-1)).bit_count());y=x^(1<<i)
 b=(-1)**((y&((1<<j)-1)).bit_count());return y^(1<<j),a*b
for mi,q in enumerate(data):
 assert q['spins']['up']==q['spins']['dn']
 N=Nall[mi]
 a,b=krylov(q['spins']['up']);D=len(a);assert D==(11 if mi==3 else 10)
 # Literal graph connectivity within each species and adjacent hopping signs.
 for ns in N:
  xs=[sum(1<<i for i in c)for c in combinations(range(D),ns)]
  seen={xs[0]};todo=deque([xs[0]])
  while todo:
   x=todo.popleft()
   for i in range(D-1):
    u,v=i,i+1
    if bool(x&(1<<u))==bool(x&(1<<v)):continue
    if not x&(1<<u):u,v=v,u
    y,sg=car(x,u,v);assert sg==1
    if y not in seen:seen.add(y);todo.append(y)
  assert len(seen)==len(xs)
 if mi<3:
  assert N[0]==N[1]
  p=F(rows[mi]['exact']['P1'][0]);L=F(first3[mi]['bits_floor']);assert L<=p<L+F(1,10**9)
  print(q['name'],'exact cyclic Gram-Schmidt, connected fixed species, spin symmetry; conditional entropy >=',str(L),'bits PASS')
 else:
  assert list(map(F,raw['alpha'][0]))==a==list(map(F,raw['alpha'][1]))
  B=[F(isqrt((v.numerator*10**18)//v.denominator),10**9)for v in b]
  assert B==list(map(F,raw['hopping_lo'][0]))==list(map(F,raw['hopping_lo'][1])) and min(B)>0
  # independent enumerate all remaining bath number states for each root occupation, exact largest diagonal.
  maxima={}
  for s,ns in enumerate(N):
   for root in [0,1]:
    maxima[s,root]=root*a[0]+max(sum(a[i]for i in c)for c in combinations(range(1,D),ns-root))
  Emax=max(maxima[0,u]+maxima[1,v]+F(q['U'])*u*v for u,v in product([0,1],repeat=2))
  Efloor=F(-866828051,25000000);gap=Emax-Efloor;den=F(ceil(gap*10**6),10**6);assert den==F(raw['denom']) and den>=gap>0 and max(B)<den
  counts=[];paths=[]
  for ns,initial in zip(N,[1,0]):
   image=Counter();nmax=0
   for C in combinations(range(D),ns):
    x=sum(1<<i for i in C)
    if (x&1)!=initial:continue
    # Explicit state-by-state adjacent swaps, unique nearest opposite occupation.
    r=next(i for i in range(1,D)if ((x>>i)&1)!=initial);y=x
    for j in reversed(range(r)):
     u,v=j,j+1
     if not y&(1<<u):u,v=v,u
     y,sg=car(y,u,v);assert sg==1
    assert y==x^1^(1<<r) and (y&1)!=initial
    image[y]+=1;nmax=max(nmax,r)
   counts.append(max(image.values()));paths.append(nmax)
  assert paths==raw['nstep']==[6,6] and prod(counts)==raw['mult']==36
  ratio=prod(B[i]/den for i in range(paths[0]))*prod(B[i]/den for i in range(paths[1]))
  assert ratio==F(raw['ratio'])
  p10=F('.890704625');assert F(rows[mi]['exact']['P10'][0])>=p10>F(1,2)
  lo=p10*ratio*ratio/prod(counts);assert lo==F(raw['p01_L'])>0
  bits=F(raw['spin_bits_floor']);assert 0<bits<=2*lo
  print(q['name'],'exact independent Krylov, maximal diagonal, literal swaps/preimages',counts,paths,'P01 >=',float(lo),'bits >=',float(bits),'PASS')
# Numeric proposal log audit only, no rigorous failure conclusion.
g=[]
for fn in ['secant_screen.log','secant_long.log','secant_pentamer.log']:
 for t in open(fn):
  x=re.search(r'gap ([^ ]+)',t)
  if x:g.append(float(x[1]))
assert len(g)==10 and max(g)<0
print('all',len(g),'numerical secant-screen gaps negative, best',max(g),'proposal nonwins only')
