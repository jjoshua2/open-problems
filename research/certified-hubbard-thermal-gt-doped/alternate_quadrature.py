from intervals import *
from itertools import product,combinations
import json
n=56;h=n//2
trig=[]
for j in range(h):
 row=[]
 for m in range(4):
  t=((2*j+1)*m)%(2*n);t=min(t,2*n-t)
  row.append(cos(PI*F(t,n)))
 trig.append(row)
def det(M):
 if not M:return F(1)
 a=[[F(v)for v in r]for r in M];d=F(1)
 for j in range(len(a)):
  p=a[j][j];assert p>0;d*=p
  for i in range(j+1,len(a)):
   b=a[i][j]/p
   for k in range(j+1,len(a)):a[i][k]-=b*a[j][k]
 return d
def mat(K,coords,sig):
 m=len(coords);ks=[[K[abs(x-a),abs(y-b)]for a,b in coords]for x,y in coords]
 C=[[F(p.l+p.u,2*D)for p in row]for row in ks]
 rad=[sum(F(p.u-p.l,2*D)for p in row)for row in ks]
 M=[[C[i][j]+(sig*rad[i]if i==j else 0)for j in range(m)]for i in range(m)]
 det(M);return M
def patch(K,L,u,T,d):
 coords=list(product(range(d[0]),range(d[1])));m=len(coords)
 v=exp(F(u,T))-1;Z=[]
 for sig,vv in [(-1,v.lower()),(1,v.upper())]:
  M=mat(K,coords,sig);Q=mat(L,coords,sig)
  Z.append(sum(vv**len(s)*det([[M[i][j]for j in s]for i in s])*det([[Q[i][j]for j in s]for i in s])for k in range(m+1)for s in combinations(range(m),k)))
 return I.raw(log(Z[0]).l,log(Z[1]).u)/m
def quad(T,mu):
 den=(exp(F(n,2))-1).lower()
 P=I(0);K={(i,j):I(0)for i,j in product(range(4),range(3))}
 for x in trig:
  for y in trig:
   e=exp((2*(x[1]+y[1])+mu)/T);P+=log(1+e);p=e/(1+e)
   for i,j in K:K[i,j]+=p*x[i]*y[j]
 P=expand(P/h**2,4*(4+(5+abs(mu))/T)/den)
 K={k:expand(v/h**2,20/den)for k,v in K.items()}
 return P,K
for r in json.load(open('rows.json')):
 T=F(r['T']);u=r['U'];rho=F(r['n']);mu,nu=map(F,r['mu'])
 P,K=quad(T,mu);Q,L=quad(T,nu)
 for dims,key in [((2,2),'same_mu_lower_2x2'),((4,2),'lower_4x2'),((3,3),'lower_3x3')]:
  f=I((u+mu)*rho/2+nu*(1-rho/2))-T*(P+Q+patch(K,L,u,T,dims))
  assert f.lower()>=F(r[key]),(r,dims)
  if dims==(2,2):assert f.upper()<=F(r['same_mu_upper_2x2_formula'])
 print(rho,u,T,'all three alternate bounds tighten or equal',flush=True)
print('PASS all36 spin-resolved patch formulas')
