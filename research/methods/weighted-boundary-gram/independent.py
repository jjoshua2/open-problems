from fractions import Fraction as F
from itertools import combinations,product
from collections import defaultdict,Counter
import json,sys
def regular(X,Y):
 V=X*Y;E=set()
 for y,x in product(range(Y),range(X)):
  a=y*X+x
  E.add(tuple(sorted((a,y*X+(x+1)%X))))
  E.add(tuple(sorted((a,((y+1)%Y)*X+x))))
 assert len(E)==2*V and all(sum(i in e for e in E)==4 for i in range(V))
 return sorted(E)
def min_squares(n,b,d):
 # independent marginal-cost construction: allocate lowest square-increment 1,3,5,.. to n slots each.
 assert 0<=b<=n*d
 increments=[2*i+1 for i in range(d)for _ in range(n)]
 return sum(increments[:b])
def analytic(V,f,r,d=4):
 vals=[]
 for b in range(d*f%2,d*min(f,V-f)+1,2):
  S=2*d*b-min_squares(f,b,d)-min_squares(V-f,b,d)
  assert 0<=S<=2*(d-1)*b
  # Construct vector of integer s by filling each entry with available mass, rather than closed formula.
  rem=S;terms=[]
  for _ in range(b):
   x=min(2*(d-1),rem);rem-=x;terms.append(x)
  assert rem==0
  val=2*b+2*sum(r**(s-(d-1))for s in terms)
  vals.append((val,b))
 return max(vals)
def car(m,p,create):
 if bool(m>>p&1)==create:return None
 return m^(1<<p),(-1)**((m&((1<<p)-1)).bit_count())
def boundary(m,E):
 R=Counter()
 for i,j in E:
  for spin in [0,1]:
   for p,q in [(2*i+spin,2*j+spin),(2*j+spin,2*i+spin)]:
    x=car(m,p,False)
    if x:
     y=car(x[0],q,True)
     if y:R[y[0]]+=-x[1]*y[1]
 return R
def literal(X,Y,f,event,r):
 V=X*Y;E=regular(X,Y)
 if event=='D0':assert 2*f==V
 P={}
 for A in combinations(range(V),f):
  A=set(A);m=0
  for i in range(V):
   if event=='Df':
    if i in A:m|=3<<(2*i)
   else:m|=1<<(2*i+(0 if i in A else 1))
  P[m]=sum(1<<i for i in A)
 def cuts(a):return sum((a>>i&1)!=(a>>j&1)for i,j in E)
 b={m:cuts(a)for m,a in P.items()};Q=defaultdict(dict)
 for m in P:
  R=boundary(m,E)
  assert len(R)==2*b[m] and all(x not in P and abs(a)==1 for x,a in R.items())
  for x,a in R.items():Q[x][m]=a
 assert all(len(a)==2 for a in Q.values())
 parity=4*f%2;top=(4*min(f,V-f)-parity)//2
 W={m:r.numerator**((x-parity)//2)*r.denominator**(top-(x-parity)//2)for m,x in b.items()}
 G1=Counter();GW=Counter();swap=defaultdict(Counter)
 for x,row in Q.items():
  m,n=row
  assert abs(row[m])==abs(row[n])==1
  assert (P[m]^P[n]).bit_count()==2 and tuple(i for i in range(V)if (P[m]^P[n])>>i&1)in E
  G1[m]+=2;G1[n]+=2;GW[m]+=W[m]+W[n];GW[n]+=W[m]+W[n];swap[m][n]+=1;swap[n][m]+=1
 for m,a in P.items():
  assert G1[m]==4*b[m]and len(swap[m])==b[m]and all(w==2 for w in swap[m].values())
  k=Counter()
  for i,j in E:
   if (a>>i&1)!=(a>>j&1):k[i]+=1;k[j]+=1
  S=0
  for n in swap[m]:
   i,j=[i for i in range(V)if (a^P[n])>>i&1];s=8-k[i]-k[j]
   assert b[n]-b[m]==2*s-6
   S+=s
  assert S==sum(v*(4-v)for v in k.values())
  assert S<=8*b[m]-min_squares(f,b[m],4)-min_squares(V-f,b[m],4)
 cap,bmax=analytic(V,f,r);weighted=max(F(GW[x],W[x])for x in P)
 assert weighted<=cap
 return dict(X=X,Y=Y,f=f,event=event,P=len(P),Q=len(Q),old=max(G1.values()),weighted=str(weighted),cert=str(cap))
def doped():
 # explicit Q with double at 0 and three adjacent empties, four singles of each spin.
 V=12;E=regular(3,4);nbr=[j if i==0 else i for i,j in E if 0 in (i,j)];empty=set(nbr[:3]);other=[i for i in range(1,V)if i not in empty]
 assert len(other)==8
 m=3
 for i in other[:4]:m|=1<<(2*i)
 for i in other[4:]:m|=1<<(2*i+1)
 assert sum(m>>(2*i)&1 for i in range(V))==5 and sum(m>>(2*i+1)&1 for i in range(V))==5
 R=boundary(m,E);v=[q for q,c in R.items()if all((q>>(2*i)&3)!=3 for i in range(V))]
 assert len(v)==6
 return dict(Q=m,empties=sorted(empty),returns=len(v))
def actual(old,new):
 B={f:analytic(64,f,r)[0]for f,r in [(25,F(123,100)),(28,F(32,25)),(32,F(63,50))]}
 assert B=={25:F(170390885908579,465216750000),28:F(2456380287,6400000),32:F(1500329017672,3906984375)}
 n=0
 for o,r in zip(old['rows'],new):
  f=o['f'];event=o['event'];assert (o['id'],event,f)==(r['id'],r['event'],r['f'])
  gap=F(o['L'])-F(o['upper']);assert gap==F(o['gap'])==F(r['gap'])
  appli=event==f or f==32 and event==0
  b=F(o['B']);oldp=b/(b+gap*gap)if gap>0 else F(1)
  assert oldp==F(o['cap'])==F(r['old_cap']) and b==F(r['old_B'])
  bn=B[f]if appli else b;cap=bn/(bn+gap*gap)if gap>0 else F(1)
  assert bn==F(r['new_B'])and cap==F(r['new_cap']) and appli==r['applicable'] and (cap<oldp)==r['strict']
  assert -(-cap.numerator*10**9//cap.denominator)==int(r['new1e9']);n+=cap<oldp
 assert n==21 and len(new)==30
 return {str(f):str(b)for f,b in B.items()}
def main(old,new):
 print('actual',actual(old,new),'21/30 exact')
 held=[]
 for x in [(3,4,1,'Df',F(1)),(3,4,5,'Df',F(5,4)),(3,4,6,'Df',F(5,4)),(3,4,6,'D0',F(5,4)),(4,4,5,'Df',F(5,4)),(4,4,8,'Df',F(5,4)),(4,4,8,'D0',F(5,4))]:
  y=literal(*x);held.append(y);print(y,flush=True)
 print('doped D0 reject',doped())
if __name__=='__main__':main(json.load(open(sys.argv[1])),json.load(open(sys.argv[2])))
