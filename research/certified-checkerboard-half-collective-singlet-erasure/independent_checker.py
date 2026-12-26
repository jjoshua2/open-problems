ROWS="[[\"1/1000\", \"131966224621/1000000000000\", \"205427865693/1000000000000\", true], [\"1/200\", \"34157545867/250000000000\", \"51464658731/250000000000\", true], [\"1/100\", \"71152428051/500000000000\", \"103198548231/500000000000\", true], [\"1/50\", \"153243267917/1000000000000\", \"207474019539/1000000000000\", true], [\"3/100\", \"40940812791/250000000000\", \"26068867827/125000000000\", true], [\"1/25\", \"86984760407/500000000000\", \"209627865693/1000000000000\", true], [\"1/20\", \"183932158731/1000000000000\", \"21070478877/100000000000\", true], [\"3/50\", \"193700459767/1000000000000\", \"211781711847/1000000000000\", true], [\"7/100\", \"101655219733/500000000000\", \"53214658731/250000000000\", true], [\"2/25\", \"212789212957/1000000000000\", \"106967779/500000000\", true], [\"9/100\", \"215012481077/1000000000000\", \"215012481077/1000000000000\", false], [\"1/10\", \"108044702077/500000000000\", \"108044702077/500000000000\", false], [\"3/25\", \"54560812577/250000000000\", \"54560812577/250000000000\", false], [\"13/100\", \"43864034677/200000000000\", \"43864034677/200000000000\", false], [\"7/50\", \"110198548231/500000000000\", \"110198548231/500000000000\", false], [\"3/20\", \"221474019539/1000000000000\", \"221474019539/1000000000000\", false], [\"1/5\", \"222705182973/1000000000000\", \"222705182973/1000000000000\", false]]\n"

from fractions import Fraction as F
from itertools import combinations,product
from collections import Counter,defaultdict
from math import isqrt
import json,sympy as sy
U=F('-.510783873');t=F(23,20);L=F('-2.874898');mcap=F('.943833');tp=F(13,2);Lp=F('-7.381460')
# Independent valence-bond spanning vectors for total four-spin singlet subspace.
def pair(s,i,j):
 a=(s>>i)&1;b=(s>>j)&1
 return 0 if a==b else 1 if a==0 else -1
V=sy.Matrix([[pair(s,0,1)*pair(s,2,3),pair(s,0,2)*pair(s,1,3)]for s in range(16)])
assert V.rank()==2
Q=V*(V.T*V).inv()*V.T
assert Q.rank()==2 and Q.T==Q and Q*Q==Q
# independent all 16 matrix-unit erasure; verify also mixed unnormalized basis via Gram.
for i in range(4):
 for a,b in product([0,1],repeat=2):
  X=sy.zeros(16)
  for s in range(16):
   if (s>>i)&1==b:X[(s&~(1<<i))|(a<<i),s]=1
  assert V.T*X*V==(V.T*V/2 if a==b else sy.zeros(2))
  assert Q*X*Q==(Q/2 if a==b else sy.zeros(16))
print('independent nonorthogonal valence-bond basis Gram and all16 erasure matrix units PASS',flush=True)
# Independent actual graph covers: incidence from each site's two crossed plaquette origins.
for l in [4,6,8,10,12,16]:
 sites=list(product(range(l),repeat=2));at=defaultdict(list);T={}
 for x,y in sites:
  if (x+y)%2:continue
  P=frozenset(((x+i)%l,(y+j)%l) for i,j in product([0,1],repeat=2))
  T[x,y]=P
  for v in P:at[v].append((x,y))
 for v,P in at.items():assert len(P)==2 and P[0][0]%2!=P[1][0]%2
 for parity in (0,1):
  own=[p for p in T if p[0]%2==parity]
  assert len(own)==l*l//4 and Counter(v for k in own for v in T[k])==Counter({v:1 for v in sites})
  opp=Counter()
  for s in own:
   near={p for v in T[s] for p in at[v] if p!=s}
   assert len(near)==4 and all(len(T[p]&T[s])==1 for p in near) and len(set().union(*(T[p]for p in near)))==16
   opp.update(near)
  assert set(opp.values())=={4}
 E=Counter(frozenset(p)for t0 in T.values()for p in combinations(t0,2))
 assert len(E)==3*l*l and set(E.values())=={1}
 # physical axial all + both diagonals across crossed plaquettes
 ax={frozenset((s,((s[0]+i)%l,(s[1]+j)%l)))for s in sites for i,j in [(1,0),(0,1)]}
 diag={frozenset(((x,y),((x+1)%l,(y+1)%l)))for x,y in sites if (x+y)%2==0}|{frozenset((((x+1)%l,y),(x,(y+1)%l)))for x,y in sites if (x+y)%2==0}
 assert not ax&diag and set(E)==ax|diag
 co=Counter();ec=Counter()
 for v,(p,q) in at.items():
  assert T[p]&T[q]=={v};co.update(T[p]|T[q]);ec.update(frozenset(e)for k in [p,q]for e in combinations(T[k],2))
 assert set(co.values())=={7} and set(ec.values())=={4} and set(ec)==set(E)
 count=max(sum(len({p2 for s in (T[p]|set(ab)) for p2 in at[s]}) for p in {p for s in ab for p in at[s]}) for ab in E)
 assert count<=48
 print('geometry',l,'literal nested max',count)
# direct Pauli S.S physical and rank2 embedded projector using local basis Gram.
P4=[[F(str(Q[i,j]))for j in range(16)]for i in range(16)]
def ld(M):
 n=len(M);v=[r[:] for r in M];piv=[]
 for k in range(n):
  p=v[k][k];assert p>0;piv.append(p)
  for i in range(k+1,n):
   q=v[i][k]/p
   if q:
    for j in range(i,n):
     v[i][j]-=q*v[k][j];v[j][i]=v[i][j]
 return min(piv)
def add(*pairs):
 n=len(pairs[0][0]);return [[sum(c*M[i][j]for M,c in pairs)for j in range(n)]for i in range(n)]
def setup(states):
 n=len(states);idx={s:i for i,s in enumerate(states)}
 I=[[F(int(i==j))for j in range(n)]for i in range(n)]
 def bond(i,j):
  V=[[F(0)for _ in states]for s in states]
  for a,s in enumerate(states):
   x=(s>>i)&1;y=(s>>j)&1;V[a][a]=F(1,4)if x==y else -F(1,4)
   if x!=y:V[idx[s^(1<<i)^(1<<j)]][a]=F(1,2)
  return V
 def tetra(S):
  H=add(*[(bond(i,j),1)for i,j in combinations(S,2)])
  mask=sum(1<<i for i in S)
  local=[sum(((s>>i)&1)<<j for j,i in enumerate(S)) for s in states]
  P=[[P4[local[a]][local[b]] if (s&~mask)==(q&~mask) else F(0)for b,q in enumerate(states)]for a,s in enumerate(states)]
  return H,P
 return I,bond,tetra
# Independent single tetra exact spectrum, H P = −3/2 P.
I,bond,tetra=setup(list(range(16)));H,P=tetra([0,1,2,3])
H=sy.Matrix(H);P=sy.Matrix(P);z=sy.Symbol('z')
assert H*P==-sy.Rational(3,2)*P
assert sy.Poly(H.charpoly(z).as_expr(),z)==sy.Poly((z+sy.Rational(3,2))**2*(z+sy.Rational(1,2))**9*(z-sy.Rational(3,2))**5,z)
for k in range(5):
 states=[s for s in range(256) if s.bit_count()==k];I,bond,tetra=setup(states);H,P=tetra([0,1,2,3])
 R=add((I,F(1,4)),*[(bond(i,i+4),-F(1,4))for i in range(4)])
 M=add((R,1),(P,-1));K=add((H,1),(I,-F(1,2)),(R,-(1+t)),(P,t))
 ld(add((I,mcap),(M,-1)));ld(add((K,1),(I,-L)))
 print('alternate encoded rational SPD',k,len(states),flush=True)
for k in range(4):
 states=[s for s in range(128) if s.bit_count()==k];I,bond,tetra=setup(states);H,P=tetra([0,1,2,3]);J,Q=tetra([0,4,5,6])
 V=add((P,1),(Q,-1))
 Z=[[sum(V[a][c]*V[c][b] for c in range(len(states)))for b in range(len(states))]for a in range(len(states))]
 ld(add((H,1),(J,1),(Z,-tp),(I,-Lp)));print('alternate pair rational SPD',k,len(states),flush=True)
b=(4*U-L)/(2*t);G=mcap*mcap/4;B=(4*U-Lp)/(4*tp)
assert b*b==F(43239304357153129,330625000000000000) and B==F(1334581127,6500000000) and G==F(890820731889,4000000000000)
assert 0<b*b<B<G<F(1,4)
def root(x):D=10**40;return F(isqrt(x*D*D//1)+1,D)
def up(x):return F(-((-x*10**12)//1),10**12)
wins=0
for T,new,old,w in json.loads(ROWS):
 T=F(T);eps=F(7,10)*T;A=b+2*eps/t;c=2*eps*G/t
 x=(A*b+root((A*b)**2+4*A*c))/2
 prev=min(G,B+eps/tp)
 assert up(prev)==F(old) and up(min(x,prev))==F(new) and (x<prev)==w
 wins+=w
 if T==F(9,100):assert x<G and x>prev
assert wins==10
print('exact all17 thermal outputs and strongest pair comparator, .09 encoded-geometry gain but pair nonwin PASS')
