from fractions import Fraction as F
from itertools import product,combinations
Q={"1":[4743416,5244044,5244044,4743416],"2":[1952383,2470882,2470882,2545052,2470882,2545052,2968600,2470882,2470882,2968600,2545052,2470882,2545052,2470882,2470882,1952383],"3":[253262,388786,388786,483755,388786,483755,564648,565240,388786,564648,483755,565240,483755,565240,565240,534819,388786,483755,564648,565240,564648,565240,774796,614989,585256,685423,685423,641879,685423,641879,754355,565240,388786,564648,483755,565240,585256,685423,685423,641879,564648,774796,565240,614989,685423,754355,641879,565240,483755,565240,565240,534819,685423,641879,754355,565240,685423,754355,641879,565240,779721,685423,685423,483755,388786,564648,585256,685423,483755,565240,685423,641879,564648,774796,685423,754355,565240,614989,641879,565240,483755,565240,685423,641879,565240,534819,754355,565240,685423,754355,779721,685423,641879,565240,685423,483755,564648,774796,685423,754355,685423,754355,779721,685423,774796,1004552,754355,774796,754355,774796,685423,564648,565240,614989,641879,565240,641879,565240,685423,483755,754355,774796,685423,564648,685423,564648,585256,388786,388786,585256,564648,685423,564648,685423,774796,754355,483755,685423,565240,641879,565240,641879,614989,565240,564648,685423,774796,754355,774796,754355,1004552,774796,685423,779721,754355,685423,754355,685423,774796,564648,483755,685423,565240,641879,685423,779721,754355,685423,565240,754355,534819,565240,641879,685423,565240,483755,565240,641879,614989,565240,754355,685423,774796,564648,641879,685423,565240,483755,685423,585256,564648,388786,483755,685423,685423,779721,565240,641879,754355,685423,565240,754355,641879,685423,534819,565240,565240,483755,565240,641879,754355,685423,614989,565240,774796,564648,641879,685423,685423,585256,565240,483755,564648,388786,565240,754355,641879,685423,641879,685423,685423,585256,614989,774796,565240,564648,565240,564648,483755,388786,534819,565240,565240,483755,565240,483755,564648,388786,565240,564648,483755,388786,483755,388786,388786,253262]}
def modeact(s,k,dag):
 occ=(s>>k)&1
 if occ==dag:return None
 return s^(1<<k),(-1)**((s&((1<<k)-1)).bit_count())
def op(s,moves):
 sign=1
 for k,dag in moves:
  z=modeact(s,k,dag)
  if z is None:return None
  s,k=z;sign*=k
 return s,sign
def coeff(q,parities):
 n=len(parities)
 a={}
 for x,y in enumerate(q):
  N=x.bit_count()
  # all up followed by all down basis from interleaved local ordered pair state
  sign=(-1)**(N*(N-1)//2+sum(parities[j]for j in range(n)if (x>>j)&1))
  a[x|(x<<n)]=sign*y
 return a
def expectation(a,ops):
 return sum(v*z[1]*a.get(z[0],0)for s,v in a.items()if(z:=op(s,ops))is not None)
def pair(a,i,j,n):
 return expectation(a,[(j,0),(n+j,0),(n+i,1),(i,1)])+expectation(a,[(i,0),(n+i,0),(n+j,1),(j,1)])
U={}
for r in (1,2,3):
 q=Q[str(r)];n=2**r;p=[i.bit_count()%2 for i in range(n)]
 A=coeff(q,p);D=sum(x*x for x in A.values())
 E=sum(pair(A,i,j,n) for i,j in combinations(range(n),2) if (i^j).bit_count()==1)
 means=[F(expectation(A,[(i,0),(n+i,0)]),D) for i in range(n)]
 m=2*means[0];assert means==[(-1)**z*m/2 for z in p]
 # Check all internal single hopping expectation zero in alternate CAR.
 assert all(expectation(A,[(j,0),(i,1)])==0 and expectation(A,[(n+j,0),(n+i,1)])==0 for i,j in combinations(range(n),2))
 # Two blocks with active-axis crossing (origin shift2 even) and, if present,
 # unused-axis crossing (origin shift1 odd), literal spin-segregated CAR.
 for axis in range(r+(r<3)):
  pp=p+[z+(axis>=r) for z in p]
  B=coeff([a*b for b in q for a in q],pp)
  i=1<<axis if axis<r else 0;j=n
  v=F(pair(B,i,j,2*n),D*D)
  assert v==-m*m/2
  assert expectation(B,[(j,0),(i,1)])==0 and expectation(B,[(2*n+j,0),(2*n+i,1)])==0
 e=F(E,D*n)-(3-F(r,2))*m*m/2
 up=F(-(-e.numerator*10**9//e.denominator),10**9)
 assert up==F(['0','-1.512499999','-1.525428668','-1.538909406'][r])
 U[r]=up;print('alternate CAR full local and two-block exterior',r,n,D,e,up)
assert U[1]>=F(-121,80) and U[3]<U[2]<F(-121,80)
