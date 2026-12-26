from fractions import Fraction as F
from itertools import product
import json
# exp(-x) enclosure via x/2**k <= 1, alternating series then repeated squaring
def expneg(x):
 assert x>=0
 k=0
 while x>1:x/=2;k+=1
 t=F(1);a=t
 for j in range(1,42):
  t*= -x/j;a+=t
 b=a+t*(-x)/42
 lo,hi=a,b
 D=10**20
 lo=F(lo.numerator*D//lo.denominator,D);hi=F(-(-hi.numerator*D//hi.denominator),D)
 for _ in range(k):
  lo=F(lo.numerator**2*D//lo.denominator**2,D);hi=F(-(-hi.numerator**2*D//hi.denominator**2),D)
 return lo,hi
def logup(x):
 assert x>=1
 k=0
 while x>2:x/=2;k+=1
 def au(x):
  z=(x-1)/(x+1);s=sum(2*z**(2*j+1)/(2*j+1)for j in range(40))
  return s+2*z**81/(81*(1-z*z))
 return au(x)+k*au(F(2))
def up(x):
 return F(-(-x.numerator*10**12//x.denominator),10**12)
def dn(x):return -up(-x)
def levels(g):return [-F(3,8)-3*g/4,F(1,8)-3*g/4,-F(5,8)+3*g/4,F(3,8)+3*g/4]
def lowerf(g,T,a,index):
 e=levels(g);e[index]+=a
 m=min(e);z=sum(k*expneg(4*(x-m)/T)[1]for k,x in zip([2,6,3,5],e));return m-T/4*logup(z)


import sympy as sy
from itertools import combinations
from collections import Counter
g=F(4,5);U=F('-.432631487')
# Literal occupied square checkerboard dimer orientation and patch counts.
for L in (4,6,8,12):
 S=list(product(range(L),repeat=2));tiles=[]
 for x,y in S:
  if (x+y)%2:continue
  p=lambda i,j:((x+i)%L,(y+j)%L)
  d,o=([p(0,0),p(1,1)],[p(1,0),p(0,1)]) if x%2==0 else ([p(1,0),p(0,1)],[p(0,0),p(1,1)])
  tiles.append((frozenset(d+o),frozenset(d),frozenset(o)))
 assert len(tiles)==L*L//2
 dims=Counter(i for t,d,o in tiles for i in d);assert len(dims)==L*L and set(dims.values())=={1}
 edges=Counter((tuple(sorted((i,j))),'side')for t,d,o in tiles for i in d for j in o)
 edges.update((tuple(sorted(d)),'dimer')for t,d,o in tiles)
 assert len(edges)==5*L*L//2 and set(edges.values())=={1}
 # All physical axial nearest side bonds, all literal parity dimer pairs.
 es={tuple(sorted(((x,y),((x+dx)%L,(y+dy)%L))))for x,y in S for dx,dy in ((1,0),(0,1))}
 ed={tuple(sorted(((x,y),((x+(-1)**y)%L,(y+(-1)**x)%L))))for x,y in S}
 assert es=={p for p,k in edges if k=='side'} and ed=={p for p,k in edges if k=='dimer'}
 pairs=[(t,u)for t,u in combinations(tiles,2)if t[0]&u[0]]
 assert len(pairs)==L*L
 site=Counter();edge=Counter();tile=Counter()
 for t,u in pairs:
  x=next(iter(t[0]&u[0]));assert len(t[0]&u[0])==1 and ((x in t[1])!=(x in u[1]))
  site.update(t[0]|u[0]);tile.update([t,u])
  for v,d,o in [t,u]:
   edge.update((tuple(sorted((i,j))),'side')for i in d for j in o)
   edge.update([(tuple(sorted(d)),'dimer')])
 assert set(site.values())=={7}and set(edge.values())=={4}and set(edge)==set(edges)and set(tile.values())=={4}
# Literal exact fixed Mz blocks, H and rank1 local projector on each tile.
def block(m):
 states=[s for s in range(128)if s.bit_count()==m];at={s:k for k,s in enumerate(states)};n=len(states);I=sy.eye(n)
 def ss4(i,j):
  H=sy.zeros(n)
  for s,k in at.items():
   H[k,k]-=1;t=s^((1<<i)|(1<<j))if((s>>i)^(s>>j))&1 else s
   H[at[t],k]+=2
  return H
 def patch(d,o):
  H=ss4(*d)/4+sy.Rational(1,5)*sum((ss4(i,j)for i in d for j in o),sy.zeros(n))
  C=3*I+sum((ss4(i,j)for i,j in combinations(d+o,2)),sy.zeros(n))/2
  P=((C-2*I)*(C-6*I)/12)*((ss4(*d)+3*I)/4)*((ss4(*o)+3*I)/4)
  assert P==P.T and P*P==P and H*P==sy.Rational(-27,20)*P
  return H,P
 ha,pa=patch((0,1),(2,3));hb,pb=patch((4,5),(0,6))
 H,A=ha+hb,pa+pb;ns=A.nullspace();K=sy.Matrix.hstack(*ns)if ns else sy.zeros(n,0)
 assert A*K==sy.zeros(n,K.cols)
 return H,A,K,pa,pb
B=[block(m)for m in range(4)]
assert sum(2*K.cols for H,A,K,pa,pb in B)==112
assert sum(2*pa.trace()for H,A,K,pa,pb in B)==8 and sum(2*pb.trace()for H,A,K,pa,pb in B)==8
# Exact Sturm/Descartes rational root isolation; all listed roots real because self-adjoint or similar to Hermitian compression.
def interval_spectrum(M):
 n=M.rows
 if not n:return []
 poly=sy.Poly(M.charpoly().as_expr())
 intervals=poly.intervals(eps=sy.Rational(1,10**20))
 assert sum(mult for pair,mult in intervals)==n
 # Independent exact count in each rational isolating interval; squarefree factors give multiplicities.
 factors=[(p,m,p.sturm())for p,m in poly.sqf_list()[1]]
 last=None
 for (a,b),mult in intervals:
  assert a<=b and (last is None or last<b)
  # SymPy count_roots includes endpoints. Distinct intervals may touch nonroot endpoints, but no duplicate counted roots.
  def count_one(p,st):
   if a==b:return int(p.eval(a)==0)
   assert p.eval(a)!=0 and p.eval(b)!=0
   def V(x):
    signs=[sy.sign(q.eval(x))for q in st];signs=[s for s in signs if s]
    return sum(u!=v for u,v in zip(signs,signs[1:]))
   return V(a)-V(b)
  count=[(count_one(p,st),m)for p,m,st in factors]
  assert sum(c for c,m in count)==1 and sum(c*m for c,m in count)==mult
  last=b
 return [(F(str(a)),F(str(b)),2*int(m))for (a,b),m in intervals]
def spec(a):
 rows=[]
 for H,A,K,pa,pb in B:
  if a is None:
   if K.cols: M=(K.T*K).inv()*K.T*H*K
   else:continue
  else:M=H+sy.Rational(a.numerator,a.denominator)*A
  rows+=interval_spectrum(M)
 assert sum(d for lo,hi,d in rows)==(112 if a is None else 128)
 return rows
def single(a):
 rows=[]
 for j,k in product(range(2),repeat=2):
  for f in range(abs(j-k),j+k+1):
   tgt=(j,k,f)==(1,1,0)
   if tgt and a is None:continue
   E=g*(f*(f+1)-j*(j+1)-k*(k+1))/2+F(j*(j+1),2)-F(3,4)
   if tgt:E+=a
   rows.append((E,E,2*f+1))
 return rows
def loglo(x):
 assert x>=1;k=0
 while x>2:x/=2;k+=1
 def au(x):
  z=(x-1)/(x+1);return sum(2*z**(2*j+1)/(2*j+1)for j in range(40))
 return au(x)+k*au(F(2))
def fbound(T,rows,C,d):
 mlo=min(a for a,b,k in rows)
 # lower F from lower energy endpoints, upper F from upper endpoints
 zup=sum(k*expneg(d*(a-mlo)/(C*T))[1]for a,b,k in rows)
 zlo=sum(k*expneg(d*(b-mlo)/(C*T))[0]for a,b,k in rows)
 # zlo can be barely below1 if unique shifted min and tiny exp; here all patch minima have multiplicity>=2 except single tilted rank1; for that exact endpoints min term exactly1.
 assert zlo>=1
 return mlo/C-T/d*logup(zup),mlo/C-T/d*loglo(zlo)
si=single(None);pi=spec(None)
cand=[('.01','.61','.61'),('.05','.61','.58'),('.1','.67','.64'),('.12','.70','.67'),('.13','.73','.70'),('.14','.77','.73'),('.15','.84','.77'),('.155','.92','.80'),('.16',None,'.84'),('.165',None,'.88'),('.17',None,'.92'),('.175',None,'1.06'),('.18',None,'1.33'),('.185',None,None),('.19',None,None),('.2',None,None)]
cache={}
rows=[]
for ts,a1,a2 in cand:
 T=F(ts);l1,u1=fbound(T,si,2,4);l2,u2=fbound(T,pi,4,7)
 if a1:
  a=F(a1);v1=dn(max(F(0),2*(fbound(T,single(a),2,4)[0]-U)/a))
 else:
  assert u1<U;v1=F(0)
 if a2:
  a=F(a2)
  if a not in cache:cache[a]=spec(a)
  v2=dn(max(F(0),2*(fbound(T,cache[a],4,7)[0]-U)/a))
 else:
  assert u2<U;v2=F(0)
 rows.append([ts,a1,a2,str(v1),str(v2),str(up(u1)),str(dn(l2)),str(up(u2))])
 print(ts,float(v1),float(v2),float(u1),float(u2),flush=True)
assert sum(F(r[4])>F(r[3])for r in rows)==13 and sum(F(r[3])==0<F(r[4])for r in rows)==5
assert rows==[[".01",".61",".61","177319888447/1000000000000","35803347081/200000000000","-189232867951/500000000000","-188985315387/500000000000","-377970630773/1000000000000"],[".05",".61",".58","125781799003/1000000000000","27331334207/200000000000","-4904147801/12500000000","-389858037679/1000000000000","-194929018839/500000000000"],[".1",".67",".64","63155632709/1000000000000","79605083457/1000000000000","-204999219977/500000000000","-101257287389/250000000000","-81005829911/200000000000"],[".12",".70",".67","39719057957/1000000000000","57273932691/1000000000000","-41738094687/100000000000","-411343299953/1000000000000","-25708956247/62500000000"],[".13",".73",".70","3570669647/125000000000","46401571287/1000000000000","-421159290769/1000000000000","-25910219833/62500000000","-414563517327/1000000000000"],[".14",".77",".73","17930564561/1000000000000","17973223579/500000000000","-424996358243/1000000000000","-208913148769/500000000000","-417826297537/1000000000000"],[".15",".84",".77","4022536813/500000000000","25970375329/1000000000000","-428891086781/1000000000000","-421131400891/1000000000000","-42113140089/100000000000"],[".155",".92",".80","706384099/200000000000","4239882847/200000000000","-86171902319/200000000000","-422799672623/1000000000000","-211399836311/500000000000"],[".16",None,".84","0","4152207259/250000000000","-108210400501/250000000000","-106119580341/250000000000","-424478321363/1000000000000"],[".165",None,".88","0","6134858207/500000000000","-434837044011/1000000000000","-213083630487/500000000000","-426167260973/1000000000000"],[".17",None,".92","0","4098745041/500000000000","-436845505191/1000000000000","-85573280191/200000000000","-213933200477/500000000000"],[".175",None,"1.06","0","223811863/50000000000","-438866640239/1000000000000","-214787824129/500000000000","-429575648257/1000000000000"],[".18",None,"1.33","0","1357828183/1000000000000","-88180019141/200000000000","-215647454379/500000000000","-431294908757/1000000000000"],[".185",None,None,"0","0","-442945514011/1000000000000","-433024088441/1000000000000","-10825602211/25000000000"],[".19",None,None,"0","0","-222501268413/500000000000","-108690773587/250000000000","-434763094347/1000000000000"],[".2",None,None,"0","0","-449149975257/1000000000000","-17530808903/40000000000","-219135111287/500000000000"]]
print('PASS 16 rows/13 improvements/5 rescues, exact root intervals and multiplicity count; compressed112, finite128; all positive-tilt 8 single/3 pair nonwins')
print('ROWS',json.dumps(rows))
