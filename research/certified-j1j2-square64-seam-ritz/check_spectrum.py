from fractions import Fraction as F
import json
from pathlib import Path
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
import sys
suffix=sys.argv[1];assert suffix in ('7','8')
rows=json.loads(Path('matrices'+suffix+'.json').read_text());out=[]
for r in rows:
 G=[[int(x)for x in t]for t in r['G']];H=[[int(x)for x in t]for t in r['H']]
 n=len(G);assert n in (7,8) and all(G[i][i]>0 and all(G[i][j]==0 for j in range(n)if i!=j)for i in range(n))
 assert all(H[i][j]==H[j][i]for i in range(n)for j in range(n))
 d=4*64*r['J_den'];S=10**12
 def test(v):
  M=[[S*H[i][j]-v*d*G[i][j]for j in range(n)]for i in range(n)]
  return pd(M)
 a,b=-4*S,0
 assert test(a)[0] and not test(b)[0]
 while b-a>1:
  m=(a+b)//2
  if test(m)[0]:a=m
  else:b=m
 ok,p0=test(a);fail,p1=test(b);assert ok and not fail
 C=r['coef'];GN=sum(C[i]*G[i][j]*C[j]for i in range(n)for j in range(n));HN=sum(C[i]*H[i][j]*C[j]for i in range(n)for j in range(n));assert F(HN,d*GN)==F(r['upper'])
 out.append(dict(J=str(F(r['J_num'],r['J_den'])),restricted_per_site=[str(F(a,S)),str(F(b,S))],raw_total=[str(F(a*256,S)),str(F(b*256,S))],trial_upper=r['upper'],lower_pivots=[str(x)for x in p0],upper_nonpositive_pivot=str(p1[-1])))
assert out==json.loads(Path('spectrum'+suffix+'.json').read_text())
print('exact rational LDL interval PASS',suffix)
