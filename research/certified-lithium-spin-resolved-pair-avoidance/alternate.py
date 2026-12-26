import json,sys,hashlib
from fractions import Fraction as F
from math import factorial
from itertools import product
cert=json.loads(sys.argv[1]);rows=json.loads(sys.argv[2])
def I(k,a):return F(factorial(k),1)/a**(k+1)
def bil(A,B,k):return sum(a*b*I(k,x+y) for x,a in A for y,b in B)
def mult(A,B):return [(x+y,a*b) for x,a in A for y,b in B]
def h(A):return sum(a*b*(x*y*I(2,x+y)/2-3*I(1,x+y)) for x,a in A for y,b in A)
# independent integrate outer from inner radius to infinity: I3(x+y)/y+I2(x+y)/y².
def J(A,B):return sum(a*b*(I(3,x+y)/x+I(2,x+y)/x**2+I(3,x+y)/y+I(2,x+y)/y**2)for x,a in A for y,b in B)
def trial(a,b):
 u=[(a,F(1))];w=[(b,F(1)),(a,-I(2,a+b)/I(2,2*a))]
 assert bil(u,w,2)==0
 S=bil(u,u,2);T=bil(w,w,2);assert S>0 and T>0
 U=mult(u,u);W=mult(w,w);X=mult(u,w)
 return 2*h(u)/S+h(w)/T+J(U,U)/S**2+(2*J(U,W)-J(X,X))/(S*T)
upper,i,j=min((trial(F(i,20),F(j,20)),i,j)for i in range(45,71)for j in range(5,31))
assert (upper,i,j)==(F(rows['U']),53,7)
print('all676 independent Slater trials via outer-tail radial integral PASS',upper)
A=F(cert['a']);B=1-A;D=F(1,2);assert A+B==1 and 2*D==1
Es=F(cert['same']);Eo=(F(cert['lower_total'])-Es)/2;assert Eo<=F(cert['opposite_lower'])
S,P,Q=cert['slots'];cs=F(2718,1000)*F(S['params'][0]);co=F(2718,1000)*F(P['params'][0]);assert cs==F(rows['Cs']) and co==F(rows['Co'])
assert sum(F(1,factorial(k))for k in range(8))>F(2718,1000)
ew=F(P['l0'])+F(Q['l0'])-co*F(P['params'][1])**2/2
es=F(S['l0'])+min(F(S['l0_second']),F(S['l1']))-cs*F(S['params'][1])**2/2
assert (es,Eo,ew)==tuple(F(rows[k])for k in ['Es','Eo','Ew'])
bs=-F(9,2)*A*(1+F(1,4));bo=-F(9,2)*(B+D)
ks=A*F(9,4);ko=(B+D)/8
assert (bs,bo,ks,ko)==tuple(F(rows[k])for k in ['Bs','Bo','same_hardy','opp_hardy'])
def cap(n,d):return min(F(1),n/d)if d>0 else F(1)
def make(r,epsilon,theta,base,screen,bare,hardy,c):
 # explicitly expand convex full/screen contribution and leftover event
 rem=epsilon/(1-epsilon);f=(1-theta)*base*(1+rem)+theta*(screen+rem*bare)
 g=epsilon*hardy/(r*r)+theta*max(F(0),1/r-c)
 return f,g
def same(r,i):return make(r,F(i,40),F(1),Es,Es,bs,ks,cs)
def opp(r,j,k):return make(r,F(j,40),F(k,40),Eo,ew,bo,ko,co)
for row in rows['rows']:
 r=F(row['r']);s0=cap(upper-es-2*Eo,max(F(0),1/r-cs));o0=cap(upper-es-2*ew,2*max(F(0),1/r-co))
 sb=(F(1),0);ob=(F(1),0,0);joint=(F(1),0,0,0)
 for i in range(37):
  f,g=same(r,i);sb=min(sb,(cap(upper-f-2*Eo,g),i))
 for j,k in product(range(37),range(41)):
  f,g=opp(r,j,k);ob=min(ob,(cap(upper-es-2*f,2*g),j,k))
 for j,k in product(range(37),range(41)):
  if F(j,40).denominator>10 or F(k,40).denominator>10:continue
  fo,go=opp(r,j,k)
  for i in range(0,37,4):
   fs,gs=same(r,i);joint=min(joint,(cap(upper-fs-2*fo,min(gs,go)),i,j,k))
 base=min(F(1),s0+2*o0);union=min(F(1),sb[0]+2*ob[0]);best=min(union,joint[0])
 vals=dict(same_residual=s0,same_best=sb[0],same_eps=F(sb[1],40),opp_residual_per_label=o0,opp_best_per_label=ob[0],opp_eps=F(ob[1],40),opp_theta=F(ob[2],40),any_residual_union=base,any_improved_union=union,any_joint=joint[0],any_best=best,joint_eps_same=F(joint[1],40),joint_eps_opp=F(joint[2],40),joint_theta_opp=F(joint[3],40))
 for k,x in vals.items():
  assert x==F(row[k]),(r,k,x,row[k])
  if k+'_ceil12'in row:assert F((x*10**12).__ceil__(),10**12)==F(row[k+'_ceil12'])
print('all11 exact rational grids, selected raw and rounded values match')
for k,j in [('same_best','same_residual'),('opp_best_per_label','opp_residual_per_label'),('any_best','any_residual_union')]:
 print(k,sum(F(r[k])<F(r[j])for r in rows['rows']))
