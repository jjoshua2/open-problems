from fractions import Fraction as F
from itertools import product
from math import comb,factorial,isqrt
import base64,gzip,json,sys
R=json.loads(gzip.decompress(base64.b64decode(sys.argv[1])))
# independent radial distance probability density polynomials for BB, BS, SS
dens=[{2:F(3),3:F(-9,4),5:F(3,16)},{2:F(3,2),3:F(-3,4)},{1:F(1,2)}]
def integral(d,a,b,p):return sum(c*(b**(n+p+1)-a**(n+p+1))/F(n+p+1) for n,c in d.items())
for d,expect in zip(dens,[F(36,35),F(6,5),F(4,3)]):
 assert integral(d,F(0),F(2),0)==1 and integral(d,F(0),F(2),1)==expect
for d,p0 in zip(dens,[F(6,5),F(1),F(1)]):assert integral(d,F(0),F(2),-1)==p0
def DP(a,b,w):
 y=b/a
 ps=[integral(d,F(0),y,0)/y+integral(d,y,F(2),-1) for d in dens]
 p=w*w*ps[0]+2*w*(1-w)*ps[1]+(1-w)**2*ps[2]
 return (1/y-p)/a
def cost(a,w):
 W=[w*w,2*w*(1-w),(1-w)**2];p0=sum(x*integral(d,F(0),F(2),-1)for x,d in zip(W,dens));mean=sum(x*integral(d,F(0),F(2),1)for x,d in zip(W,dens))
 return p0/(2*a)+a*mean/2
assert cost(F(27,25),F(1))==F(8749,7875)
def up(x,D=10**12):return F(-((-x*D).numerator//(-x*D).denominator),D)
# exact fixed grid alternative using radial probability-shell integrals
grid={}
for b in map(F,['.1','.25','.4','.5','.6','.75','1']):
 g=[]
 for a0,w0 in product(range(70,201),range(5)):
  a=F(a0,100);w=F(w0,4);d=DP(a,b,w);k=cost(a,w);assert d>0
  g.append((a,w,k,d))
 grid[b]=g
def verify(c,rows):
 for z in rows:
  b=F(z["b"]);g=grid[b]
  v,a,w=min((2*(k-c)/d,a,w)for a,w,k,d in g)
  base=2*(F(8749,7875)-c)/DP(F(27,25),b,F(1))
  assert (up(v),a,w,up(base),min(1,up(v)))==(F(z["cap"]),F(z["a"]),F(z["w"]),F(z["baseline"]),F(z["close_fraction"]))
  assert v>=0 and v<=base
finite=R["finite"];tdl=R["tdl"];asym=R["asymptotic"]
for r in finite+tdl:
 verify(F(r["c"]),r["caps"]);verify(F(r["cHF"]),r["HF_caps"])
verify(F("1.106102586708"),asym)
print("exact independent shell density and all",2*7*(len(finite)+len(tdl))+7,"cap grid rows (including HF and asymptote) match")
# independent similarity classification via direct determinant and Gram of both columns, exhaustive bounded range
def compatible(g,N):
 found=[]
 for i,j in product(range(-N,N+1),repeat=2):
  if not (i or j):continue
  # complex multiplication matrix
  if g=="square":x=(i,j);y=(-j,i);norm=lambda p:p[0]**2+p[1]**2
  else:x=(i,j);y=(-j,i+j);norm=lambda p:p[0]**2+p[0]*p[1]+p[1]**2
  det=x[0]*y[1]-x[1]*y[0]
  if det==N:
   assert norm(x)==norm(y)==N
   found.append((i,j))
 return found
cache={};compat=0;wins=0;gain=0
for r in finite:
 key=(r['g'],r['N'])
 if key not in cache:cache[key]=compatible(*key)
 same=bool(cache[key]);assert same==(r["trial"] is not None)
 if same:
  compat+=1;assert tuple(r['trial']['pair'])in cache[key];wins+=r['trial']['HF_win']
 gain+=sum(F(a["cap"])<F(b["cap"])for a,b in zip(r["caps"],r["HF_caps"]))
assert (compat,wins,gain)==(27,25,175)
assert all(F(r["caps"][3]["cap"])<1 for r in finite)
print("50 finite rows 27 compatible, 25 HF upper wins, 175 cap improvements, all50 half-radius <1")
print("TDL rows",len(tdl),"HF wins",sum(x['trial']['HF_win']for x in tdl),"cap gains",sum(F(a["cap"])<F(b["cap"])for x in tdl for a,b in zip(x["caps"],x["HF_caps"])))
print("asym .5",asym[3]["cap"],"asym 1",asym[-1]["cap"])
# radial moments via beta recurrence not factorial code; angular series coefficients independent combinatorial recurrence.
for p in range(1,9):
 m=[F(1)]
 for k in range(1,13):m.append(m[-1]*k/F(2*p+k+1))
 assert all(m[k]==F(factorial(k)*factorial(2*p+1),factorial(2*p+k+1))for k in range(13))
 c=F(1)
 for k in range(1,13):
  c*=F((2*k-1)**2,(2*k)**2);assert c==F(comb(2*k,k)**2,16**k)
  assert sum(comb(k,j)**2*m[j]*m[k-j]for j in range(k+1))<=4**k
print("PASS exact independent compact radial recurrence and angular coefficients")
