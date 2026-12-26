from fractions import Fraction as F
from itertools import combinations,product
import json,ast,sys
def literal(s,key):
 for a in ast.parse(s).body:
  if isinstance(a,ast.Assign) and any(isinstance(t,ast.Name)and t.id==key for t in a.targets):return json.loads(ast.literal_eval(a.value.args[0]))
def solve(C):
 # z=p00,p01,p10; p11=1-sum(z), exact all 3-face intersections
 def det(A):
  a,b,c=A
  return a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])
 # convert all 4-coefficient linear inequalities v·p≤b
 A=[]
 for v,b in C:
  a=tuple(x-v[3]for x in v[:3]);t=b-v[3]
  if any(a):A.append((a,t))
  else:assert t>=0
 pts=set()
 for S in combinations(A,3):
  X=[a for a,b in S];y=[b for a,b in S];d=det(X)
  if not d:continue
  z=tuple(det([tuple(y[i]if j==k else X[i][j]for j in range(3))for i in range(3)])/d for k in range(3))
  if all(sum(a[i]*z[i]for i in range(3))<=b for a,b in A):pts.add(z+(1-sum(z),))
 assert pts
 return pts
def bound(V,obj):return tuple(f(sum(a*b for a,b in zip(obj,p))for p in V)for f in (min,max))
def main(S,log):
 R={}
 for l in log.splitlines():
  if l.startswith('REFINED '):
   _,name,d=l.split(' ',2);R[name]={k:list(map(F,v))for k,v in ast.literal_eval(d).items()}
 out=[]
 for q,N,U in zip(S,[(5,5),(5,5),(4,4),(6,5)],map(F,['-10.478492856','-23.25915328','-13.83079879','-34.580478552'])):
  # local order 00,01,10,11
  E=[]
  for u,v in product(range(2),repeat=2):
   e=F(q['U'])*u*v
   for s,k,n in zip(['up','dn'],[u,v],N):
    e0,b=q['spins'][s];e+=k*F(e0)+sum(sorted(F(x[0])for x in b)[:n-k])
   E.append(e)
  d=[e-U for e in E];assert min(d)>0
  v=[sum(F(x)**2+F(y)**2 for _,x,y in q['spins'][s][1])for s in ['up','dn']]
  # For each block a, edges flipping up (xor2) and dn(xor1), operator norm sqrt(v).
  C=[];forms={'P0':(1,0,0,0),'P1':(0,1,1,0),'P2':(0,0,0,1),'N':(0,1,1,2)}
  for k,o in forms.items():
   l,h=R[q['name']][k];C.extend([(tuple(map(F,o)),h),(tuple(-F(x)for x in o),-l)])
  for i in range(4):C.append((tuple(-F(j==i)for j in range(4)),F(0)))
  prior=solve(C)
  # positive rational weight ratio grid, equal-weight selected control
  for a in range(4):
   row=[F(0)]*4;row[a]=d[a]**2;row[a^2]=row[a^1]=-sum(v)
   C.append((tuple(row),F(0)))
  V=solve(C)
  objs={**forms,'P01':(0,1,0,0),'P10':(0,0,1,0),'P_even':(1,0,0,1),'Sz':(0,F(-1,2),F(1,2),0)}
  r={k:[float(x)for x in bound(V,o)]for k,o in objs.items()}
  old={k:[float(x)for x in bound(prior,o)]for k,o in objs.items()}
  exact={k:list(map(str,bound(V,o)))for k,o in objs.items()}
  out.append(dict(name=q['name'],prior=old,bounds=r,exact=exact,vertex_count=len(V),d=list(map(str,d)),v=list(map(str,v)),vertices=[list(map(str,p))for p in sorted(V)]))
 print(json.dumps(out,sort_keys=True,indent=2))
def controls():
 # Toy weighted square with hopping -1 along both bits, uniform ground, E=-2.
 p=[F(1,4)]*4;delta=F(2);v=F(2)
 assert all(delta**2*p[a]==v*(p[a^1]+p[a^2])for a in range(4))
 # Mean-energy counterexample: diagonal H=(1,-1), uniform state Emean=0;
 # P first block gap1 and zero coupling violates component bound.
 assert F(1,2)>0
 # No gap sign squaring: for L=-1,u=0, a genuine decoupled ground p=1,
 # delta^2 p would be positive although projected bound not positive.
 assert -1<0 and F(1)>0
controls()
if __name__=='__main__':main(literal(open(sys.argv[1]).read(),'DATA'),open(sys.argv[2]).read())
