from fractions import Fraction as F
from itertools import combinations,product
import json
from pathlib import Path
T=[]
def sqmin(n,s):
 q,r=divmod(s,n);assert 0<=q<=4 and (q!=4 or r==0)
 return n*q*q+r*(2*q+1)
def caps(h,Amax,Acap,k):
 N=64;M=128;n=N-h
 V={q:{}for q in ('old','off','cre','creoff','ann','annoff','trace')}
 for A in range(Amax+1):
  Bo=4*h-2*A;Bh=2*A;po=sqmin(n,Bo);ph=sqmin(h,Bh)
  f4=5*n+9*Bo-2*po+8*Bh-2*ph;of4=10*Bo-2*po+8*Bh-2*ph
  R=A*(M-4*h+9+A)-ph
  W=5*n*(A+1)+(9-A)*Bo-2*po
  Wo=5*n*A+(10-A)*Bo-2*po
  vals=[A+F(k,M)*(F(f4,4)-A),A+F(k,M)*(F(of4,4)-A),(F(R,M)if k==1 else F(A))+F(k,M)*(F(f4,4)-A),(F(R,M)if k==1 else F(A))+F(k,M)*(F(of4,4)-A),F(k*W,4*M),F(k*Wo,4*M),F(5*n-Bo,4)]
  for key,v in zip(V,vals):V[key][A]=v
 def primal(vals):
  cand=[x for a,x in vals.items()if a<=Acap]
  for a,b in combinations(vals,2):
   if a<=Acap<=b:
    p=F(b-Acap,b-a);cand.append(p*vals[a]+(1-p)*vals[b])
  return max(cand)
 w={q:primal(v)for q,v in V.items()}
 return min(w[q]for q in ['old','cre','ann','trace']),min(w[q]for q in ['off','creoff','annoff'])

r=json.loads(Path('trial_rows.json').read_text())[0]
A=F(r['A']);K={k:caps(14,20,A,k)for k in (1,2,4,8,16)}
M={str(r):dict(single=str(min(K[1][0],K[r][0]/r)),trace=str(min(K[2][0],K[2*r][0]/r)),offsingle=str(min(K[1][1],K[r][1]/r)),offtrace=str(min(K[2][1],K[2*r][1]/r)))for r in (1,2,4,8)}
assert dict(A=str(A),K={str(k):list(map(str,v))for k,v in K.items()},orbit=M,pi_single=str(min(K[1][0],K[2][0]/2)))==json.loads(Path('pairing_rows.json').read_text())
print('exact improved A and momentum caps PASS')
print('numeric',float(K[1][0]),float(min(K[1][0],K[8][0]/8)),float(min(K[2][0],K[16][0]/8)))
