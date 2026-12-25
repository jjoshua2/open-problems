"""Independent integer vector oracle for commuting involution character projection."""
from itertools import product
from fractions import Fraction as F
from functools import reduce
def mv(A,x):return [sum(a*b for a,b in zip(r,x)) for r in A]
def mm(A,B):
 return [[sum(a*b for a,b in zip(r,c)) for c in zip(*B)]for r in A]
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def ident(n):return [[int(i==j)for j in range(n)]for i in range(n)]
def transpose(A):return list(map(list,zip(*A)))
def add(x,y):return [a+b for a,b in zip(x,y)]
def scal(x,s):return [s*a for a in x]
I=ident(4)
U=[[0,1,0,0],[1,0,0,0],[0,0,0,1],[0,0,1,0]]
V=[[1,0,0,0],[0,1,0,0],[0,0,-1,0],[0,0,0,-1]]
H=[[2,3,0,0],[3,2,0,0],[0,0,8,-2],[0,0,-2,8]]
psi=[1,-2,3,4]
def check(gs,H,psi):
 for g in gs:
  assert transpose(g)==g and mm(g,g)==I and mm(g,H)==mm(H,g)
 assert all(mm(g,h)==mm(h,g)for g in gs for h in gs)
 B=dot(psi,psi);E=dot(psi,mv(H,psi));nS=0;hS=0;rows=[]
 for ch in product((-1,1),repeat=len(gs)):
  # Literal unnormalized projected vector Q=product(I+chi U) psi.
  w=psi
  for g,s in zip(gs,ch):w=add(w,scal(mv(g,w),s))
  n=dot(w,w);e=dot(w,mv(H,w));a=dot(psi,w);b=dot(psi,mv(H,w))
  assert n==2**len(gs)*a and e==2**len(gs)*b
  nS+=a;hS+=b
  if a:
   assert n>0 and all(mv(g,w)==scal(w,s)for g,s in zip(gs,ch))
   eq=F(b,a);delta=eq-F(E,B)
   assert delta==F(B*b-E*a,B*a)
   rows.append((ch,str(eq),str(delta),str(F(a,2**len(gs)*B))))
  else:assert not n and not e and not b
 assert nS==2**len(gs)*B and hS==2**len(gs)*E
 assert min(F(r[1])for r in rows)<=F(E,B)
 return rows
print('independent pair',check([U,V],H,psi))
print('dependent generators',check([U,V,mm(U,V)],H,psi))
assert len(check([U,V,mm(U,V)],H,psi))==4
assert len(check([U,V],H,[2,2,0,0]))==1
Hbad=[r[:] for r in H];Hbad[0][0]+=1
assert mm(U,Hbad)!=mm(Hbad,U)
print('dependent character zero-norm and noncommuting alternate controls PASS')
