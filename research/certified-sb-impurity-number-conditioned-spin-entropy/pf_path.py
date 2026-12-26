from fractions import Fraction as F
from itertools import product
from math import isqrt,comb
import json,ast
def literal(s,key):
 for a in ast.parse(s).body:
  if isinstance(a,ast.Assign) and any(isinstance(t,ast.Name)and t.id==key for t in a.targets):return json.loads(ast.literal_eval(a.value.args[0]))
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def lanczos(spin):
 e,b=spin;assert all(w==0 for eps,v,w in b);D=len(b)+1
 def mv(x):return [F(e)*x[0]+sum(F(v)*x[j]for j,(eps,v,w)in enumerate(b,1))]+[F(v)*x[0]+F(eps)*x[j]for j,(eps,v,w)in enumerate(b,1)]
 W=[[F(1)]+[F(0)]*(D-1)];alpha=[];b2=[]
 for j in range(D):
  x=W[j];norm=dot(x,x);assert norm>0
  y=mv(x);a=dot(x,y)/norm;alpha.append(a)
  beta=norm/dot(W[j-1],W[j-1])if j else F(0)
  y=[t-a*v-(beta*W[j-1][i]if j else 0)for i,(t,v)in enumerate(zip(y,x))]
  if j+1<D:
   assert dot(y,y)>0 and all(dot(y,z)==0 for z in W)
   b2.append(dot(y,y)/norm);W.append(y)
  else:assert not any(y)
 return alpha,b2
def sqrt_lo(x,Q=10**9):
 a=isqrt(x.numerator*Q*Q//x.denominator);v=F(a,Q)
 assert v*v<=x and v>0
 return v
def main(S):
 q=S[-1];N=(6,5);A=[];B=[]
 for s in ['up','dn']:
  a,b=lanczos(q['spins'][s]);A.append(a);B.append(list(map(sqrt_lo,b)))
 # bound denominator by maximal diagonal of chain Hamiltonian, minus certified E_lower.
 emax=max(F(q['U'])*u*v+sum(k*A[s][0]+sum(sorted(A[s][1:],reverse=True)[:N[s]-k])for s,k in enumerate((u,v)))for u,v in product(range(2),repeat=2))
 E_lower=F('-34.673122040');denom=emax-E_lower;assert denom>0
 denom=F(-(-denom.numerator*10**6//denom.denominator),10**6);assert denom>=emax-E_lower
 assert all(t<denom for b in B for t in b)
 # up path move nearest vacancy to root (at most Nup); down path move nearest occupied bath to root (at most D-Ndn).
 nstep=(N[0],len(A[1])-N[1]);ratio=F(1)
 for s,k in enumerate(nstep):
  for j in range(k):ratio*=B[s][j]/denom
 # at most N_up*(D-N_dn) source preimages for target, verified exhaustive separate configurations.
 def mapping(D,k,initial):
  from itertools import combinations
  counts={}
  for p in combinations(range(D),k):
   x=sum(1<<j for j in p)
   if x&1!=initial:continue
   r=next(j for j in range(1,D)if ((x>>j)&1)!=initial)
   y=x^1^(1<<r)
   counts[y]=counts.get(y,0)+1
  return max(counts.values())
 mult=mapping(len(A[0]),N[0],1)*mapping(len(A[1]),N[1],0);assert mult<=nstep[0]*nstep[1]
 prior=F('.890704625') # conservative previous exact Schur p10 floor
 eps=prior*ratio*ratio/mult
 # if P1≤1, average conditioned spin entropy ≥2 min(p10,p01) bits.
 # p10>=prior>.5, hence p01≤1−p10<p10.
 assert prior>F(1,2)and eps>0
 # outward floor at powers of ten chosen not round to zero.
 e=0
 while eps< F(1,10**e):e+=1
 lo=F(1,10**e)
 print(json.dumps(dict(name=q['name'],alpha=[list(map(str,a))for a in A],hopping_lo=[list(map(str,b))for b in B],denom=str(denom),denom_decimal=float(denom),nstep=nstep,mult=mult,ratio=str(ratio),p01_L=str(eps),p01_decimal=float(eps),spin_bits_floor=str(2*lo),spin_bits_decimal=float(2*lo)),indent=2))
if __name__=='__main__':
 import sys
 main(literal(open(sys.argv[1]).read(),'DATA'))
