from fractions import Fraction as F
import json
from pathlib import Path
R=json.loads(Path('matrices13.json').read_text())
g0=[[int(x)for x in r]for r in R[1]['G']];h1=[[int(x)for x in r]for r in R[1]['H']]
g9=[[int(x)for x in r]for r in R[0]['G']];h9=[[int(x)for x in r]for r in R[0]['H']]
d=[1,9,10,10,10,10,9,81,1,1,9,9,1]
assert all(g9[i][j]==g0[i][j]*d[i]*d[j]for i in range(13)for j in range(13))
assert all(h9[i][j]%(d[i]*d[j])==0 for i in range(13)for j in range(13))
h2=[[10*h1[i][j]-h9[i][j]//(d[i]*d[j])for j in range(13)]for i in range(13)];h0=[[h1[i][j]-h2[i][j]for j in range(13)]for i in range(13)]

def pd(A):
 M=[[F(x)for x in r]for r in A];p=[]
 for i in range(len(M)):
  d=M[i][i]
  if d<=0:return False,p+[d]
  p.append(d)
  for j in range(i+1,len(M)):
   for k in range(j,len(M)):
    M[j][k]-=M[i][j]*M[i][k]/d;M[k][j]=M[j][k]
 return True,p
assert pd(g0)[0]
L=F(-102231992549,200000000000);N=64;S=10**12
def fl(q,s=10**12):return F((q*s).__floor__(),s)
def ce(q,s=10**12):return F((q*s).__ceil__(),s)
out=[]
for j,alpha,depth in [(F(4,5),F(-51,100),4),(F(9,10),F(-58,100),7),(F(1),F(-6445,10000),7)]:
 H=[[j.denominator*h0[i][k]+j.numerator*h2[i][k]for k in range(13)]for i in range(13)]
 def ok(v):return pd([[S*H[i][k]-v*256*j.denominator*g0[i][k]for k in range(13)]for i in range(13)])
 a,b=-4*S,0
 assert ok(a)[0] and not ok(b)[0]
 while b-a>1:
  m=(a+b)//2
  if ok(m)[0]:a=m
  else:b=m
 U=F(b,S);d=j-F(13,20);c=(U-L)/(6*d);sing=F(1,4)-3*c
 # independently audited Neel moment lemma: K >=4d(t-A), RHS v^2(v-A) <= 5*1.5/(4d N^2).
 A=F(3,8)+(U-L)/(4*d);rhs=F(15,2)/(4*d*N*N)
 k0=0;k1=S
 def pred(k):
  v=F(k,S);return v>=A and v*v*(v-A)>rhs
 assert pred(k1) and not pred(k0)
 while k1-k0>1:
  m=(k0+k1)//2
  if pred(m):k1=m
  else:k0=m
 v=F(k1,S);cap=min(ce(v*v+2*A/N),ce(A/2+2*A/N),F(17,64))
 gap=alpha-U;T=fl(F(10,7)*gap,10**9);assert gap>0
 out.append(dict(J=str(j),energy=[str(F(a,S)),str(U)],diagonal_component_upper=str(ce(c)),diagonal_singlet_mean_lower=str(fl(sing)),neel_vector_square_upper=str(cap),neel_a=str(A),neel_v=str(v),class_floor=str(alpha),depth=depth,gap=str(gap),thermal_T=str(T),lower_pivots=[str(x)for x in ok(a)[1]],upper_pivot=str(ok(b)[1][-1])))
assert out==json.loads(Path('physical_rows.json').read_text())
print('same-state affine 13D, exact secant, Neel root and entropy PASS')
