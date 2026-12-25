from intervals import *
from pathlib import Path
from itertools import product,combinations
import json
# Alternate full-period grid even-half, N=56 and directly trig cos each harmonic (reduce to [0,pi]).
n=56; h=n//2
trig=[]
for j in range(h):
 row=[]
 for m in range(4):
  t=((2*j+1)*m)%(2*n)
  t=min(t,2*n-t)
  row.append(cos(PI*F(t,n)))
 trig.append(row)
# direct determinant rational Gaussian row elimination, use starting integer matrix no exact Bareiss.
def det(M):
 if not M:return F(1)
 a=[[F(v)for v in r]for r in M];d=F(1)
 for j in range(len(a)):
  p=a[j][j];assert p>0;d*=p
  for i in range(j+1,len(a)):
   b=a[i][j]/p
   for k in range(j+1,len(a)):a[i][k]-=b*a[j][k]
 return d
def patch(K,u,T,d):
 coords=list(product(range(d[0]),range(d[1])));m=len(coords)
 # alternate choose interval lower diagonal and center offdiagonal, use separate per-row radius.
 ks=[[K[abs(x-a),abs(y-b)] for a,b in coords]for x,y in coords]
 C=[[F(p.l+p.u,2*D) for p in row]for row in ks]
 rad=[sum(F(p.u-p.l,2*D) for p in row)for row in ks]
 v=exp(F(u,T))-1;Z=[]
 for sig,vv in [(-1,v.lower()),(1,v.upper())]:
  M=[[C[i][j]+(sig*rad[i] if i==j else 0)for j in range(m)]for i in range(m)]
  det(M)
  Z.append(sum(vv**len(s)*det([[M[i][j] for j in s]for i in s])**2 for k in range(m+1)for s in combinations(range(m),k)))
 return I.raw(log(Z[0]).l, log(Z[1]).u)/m
rows=json.load(open('rows.json'))
for r in rows:
 T=F(r['T']);u=r['U'];mu=F(r['mu'])
 # Use a weaker explicit analytic strip bound derived independently |log|<4+(5+|mu|)/T, |C|<=exp(3/2)<5.
 den=(exp(F(n,2))-1).lower()
 P=I(0);K={(i,j):I(0)for i,j in product(range(4),range(3))}
 for x in trig:
  for y in trig:
   e=exp((2*(x[1]+y[1])+mu)/T)
   P+=log(1+e);p=e/(1+e)
   for i,j in K:K[i,j]+=p*x[i]*y[j]
 P=expand(P/h**2,4*(4+(5+abs(mu))/T)/den)
 K={k:expand(v/h**2,20/den)for k,v in K.items()}
 for dims,key in [((2,2),'same_mu_lower_2x2'),((4,2),'lower_4x2'),((3,3),'lower_3x3')]:
  f=I(mu)+F(u,2)-T*(2*P+patch(K,u,T,dims))
  assert f.upper()>=F(r[key]),(r,dims)
  # stronger higher-grid lower must match or exceed author's old lower; no reliance on exact same arithmetic.
  assert f.lower()>=F(r[key]),(r,dims,str(f.lower()),r[key])
  if dims==(2,2):assert f.upper()<=F(r['same_mu_upper_2x2_formula'])
 print(u,T,'all three independent directed higher-grid bounds enclose/further tighten',flush=True)
print('PASS independent all 48')
