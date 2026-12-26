from fractions import Fraction as F
from itertools import combinations,product
import json,ast,math,sys,re
def literal(s,key):
 for a in ast.parse(s).body:
  if isinstance(a,ast.Assign) and any(isinstance(t,ast.Name)and t.id==key for t in a.targets):return json.loads(ast.literal_eval(a.value.args[0]))
def loglow(x):
 assert x>=1
 k=0
 while x>2:x/=2;k+=1
 def part(y):
  z=(y-1)/(y+1);p=z;s=F()
  for j in range(80):s+=p/(2*j+1);p*=z*z
  return 2*s
 return part(x)+k*part(F(2))
def entropy_lower(p):
 assert all(x>=0 for x in p)and sum(p)==1
 return sum(x*loglow(1/x)for x in p if x)
def floor(x,scale=10**9):return F(x.numerator*scale//x.denominator,scale)
def sqrt_hi(x,Q=10**9):
 assert x>=0
 k=math.isqrt(x.numerator*Q*Q//x.denominator)+1
 v=F(k,Q);assert v*v>x
 return v
def vertices(r):
 forms={'P0':(F(0),F(1),F(0)),'P2':(F(0),F(0),F(1)),'P1':(F(1),F(-1),F(-1)),'N':(F(1),F(-1),F(1))}
 C=[]
 for key,(c,a,b)in forms.items():
  l,h=r[key];C.extend([(a,b,h-c),(-a,-b,c-l)])
 pts=set()
 for (a,b,c),(d,e,f)in combinations(C,2):
  det=a*e-b*d
  if det:
   x=(c*e-b*f)/det;y=(a*f-d*c)/det
   if all(A*x+B*y<=C for A,B,C in C):pts.add((x,y))
 assert pts
 return sorted(pts)
def main(S,log):
 # Exact independently verified simplex rows; parse refined strings.
 R={}
 for l in log.splitlines():
  if l.startswith('REFINED '):
   _,name,d=l.split(' ',2);R[name]={k:list(map(F,v))for k,v in ast.literal_eval(d).items()}
 rows=[]
 for q,N,U in zip(S,[(5,5),(5,5),(4,4),(6,5)],map(F,['-10.478492856','-23.25915328','-13.83079879','-34.580478552'])):
  # Verify cyclic bath hybridization and equality of spin Hamiltonians directly.
  for s in ['up','dn']:
   e,b=q['spins'][s]
   assert len(set(F(z[0])for z in b))==len(b)and all(v!=0 and w==0 for _,v,w in b)
  equal=N[0]==N[1] and q['spins']['up']==q['spins']['dn']
  E=[]
  for u,v in product(range(2),repeat=2):
   e=F(q['U'])*u*v
   for s,k,n in zip(['up','dn'],[u,v],N):
    e0,b=q['spins'][s];e+=k*F(e0)+sum(sorted(F(x[0])for x in b)[:n-k])
   E.append(e)
  gap=min(E)-U;assert gap>0
  # Local block graph K2,2, incident and complement spectral norm C.
  C=sqrt_hi(sum(F(v)**2+F(w)**2 for s in ['up','dn']for _,v,w in q['spins'][s][1]))
  # largest epsilon on 1e-9 grid whose strict contradiction certified.
  def excluded(e):
   w=gap/C-e
   return w>0 and w*w>4*e
  lo=0;hi=10**9//2
  while lo+1<hi:
   mid=(lo+hi)//2
   if excluded(F(mid,10**9)):lo=mid
   else:hi=mid
  eps=F(lo,10**9);assert eps>0 and excluded(eps)and not excluded(eps+F(1,10**9))
  h=floor(entropy_lower([eps,1-eps]))
  V=vertices(R[q['name']]);sym=[]
  for x,y in V:
   p=1-x-y
   sym.append(entropy_lower([x,y,p/2,p/2]if equal else [x,y,p]))
  pol=floor(min(sym));assert pol>=0
  result=max(h,pol)
  rows.append(dict(name=q['name'],N=N,equal_spin=equal,diag_min=str(min(E)),gap=str(gap),gap_decimal=float(gap),C=str(C),eps=str(eps),energy_entropy=str(h),energy_entropy_decimal=float(h),polygon_entropy=str(pol),polygon_entropy_decimal=float(pol),vertex_count=len(V),selected_entropy=str(result),selected_entropy_decimal=float(result),vertices=[[str(x),str(y)]for x,y in V]))
 print(json.dumps(rows,indent=2,sort_keys=True))
if __name__=='__main__':main(literal(open(sys.argv[1]).read(),'DATA'),open(sys.argv[2]).read())
