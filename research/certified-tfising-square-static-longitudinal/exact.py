from fractions import Fraction as F
from itertools import product
from math import factorial,ceil
import numpy as np,json
h=F(61,20);q=20
pts=list(product(range(2),range(3)));n=len(pts);d=1<<n
E=[(i,j)for i,p in enumerate(pts)for j,r in enumerate(pts)if i<j and abs(p[0]-r[0])+abs(p[1]-r[1])==1]
assert len(E)==7
z=np.array([[1-2*(t>>i&1)for i in range(n)]for t in range(d)],dtype=object)
diag=q*sum(z[:,i]*z[:,j]for i,j in E)
flips=[np.array([t^(1<<i)for t in range(d)])for i in range(n)]
def left(A):
 out=diag[:,None]*A
 for idx in flips:out+=61*A[idx,:]
 return out
js=[pts.index((0,0)),pts.index((0,1))]
def bounds(T):
 beta=1/T;B=F(len(E))+h*n;v=beta*B;eb=F(3)**ceil(v)
 M=1
 while True:
  remZ=eb*v**(M+1)/factorial(M+1);remC=beta*eb*v**M/factorial(M)
  if max(remZ,remC)<F(1,10**18):break
  M+=1
 x=beta/q;a,b=x.numerator,x.denominator;den=b**M*factorial(M)
 w=[a**k*b**(M-k)*(factorial(M)//factorial(k))for k in range(M+1)]
 A=np.eye(d,dtype=object);Bs=[np.zeros((d,d),dtype=object)for _ in js]
 Z=w[0]*d;C=[[0]*n for _ in js]
 for k in range(1,M+1):
  Bs=[left(B)+z[:,j,None]*A for j,B in zip(js,Bs)]
  A=left(A);Z+=w[k]*sum(np.diag(A))
  for k0,Bb in enumerate(Bs):
   dd=np.diag(Bb)
   for i in range(n):C[k0][i]+=w[k]*sum(dd*z[:,i])
 Z=F(int(Z),den*d);assert Z>remZ
 out=[]
 for j,row in zip(js,C):
  for i,rr in enumerate(row):
   v=F(q*int(rr),den*d)
   corners=[a/b for a in (v-remC,v+remC)for b in (Z-remZ,Z+remZ)]
   out.append({'source_pair':[i,j],'disp':list(sorted((abs(pts[i][0]-pts[j][0]),abs(pts[i][1]-pts[j][1])))),'L':str(min(corners)),'U':str(max(corners))})
 best={}
 for r in out:
  k=tuple(r['disp']);best[k]=max(best.get(k,F(0)),F(r['L']))
 assert set(best)=={(0,0),(0,1),(0,2),(1,1),(1,2)}
 total=sum(best[tuple(sorted((abs(dx),abs(dy))))]for dx,dy in product(range(-2,3),repeat=2)if tuple(sorted((abs(dx),abs(dy))))in best)
 near=best[(0,1)]
 diff={}
 for mode in ['checker','stripe']:
  diff[mode]=sum((1-(-1)**((dx+(dy if mode=='checker'else 0))%2))*best[tuple(sorted((abs(dx),abs(dy))))]for dx,dy in product(range(-2,3),repeat=2)if tuple(sorted((abs(dx),abs(dy))))in best)
 return {'T':str(T),'M':M,'normB':str(B),'RZ':str(remZ),'RC':str(remC),'local':out,'best':{str(k):str(v)for k,v in best.items()},'uniform_L':str(total),'NN_L':str(near),'diff_L':{k:str(v)for k,v in diff.items()},'all_other_L8':str(16*near/64),'all_other_L16':str(16*near/256)}
def public(r):
 return {'T':r['T'],'M':r['M'],'chi0_L':float(F(r['uniform_L'])),'checker_gap':float(F(r['diff_L']['checker'])),'stripe_gap':float(F(r['diff_L']['stripe'])),'T4_cap':1.25,'strict':F(r['uniform_L'])>F(5,4)}
def high(T):
 x=2/T;assert x<18
 e=sum(x**k/F(factorial(k))for k in range(17))+(x**17/F(factorial(17)))/(1-x/18)
 t=(e-1)/(e+1)
 if 3*t>=1:return None
 return (1+4*t/(1-3*t))/T
def geometry():
 for L in (8,16):
  edges={tuple(sorted(((x,y),((x+a)%L,(y+b)%L))))for x,y in product(range(L),repeat=2)for a,b in [(1,0),(0,1)]}
  assert len(edges)==2*L*L
  for origin,swap,sx,sy in product(product(range(L),repeat=2),[0,1],[-1,1],[-1,1]):
   p=[((origin[0]+sx*(y if swap else x))%L,(origin[1]+sy*(x if swap else y))%L)for x,y in pts]
   assert len(set(p))==6
   actual={(i,j)for i in range(6)for j in range(i+1,6)if tuple(sorted((p[i],p[j])))in edges}
   assert actual==set(E)
  D=[(x,y)for x,y in product(range(-2,3),repeat=2)if tuple(sorted((abs(x),abs(y))))in {(0,0),(0,1),(0,2),(1,1),(1,2)}]
  assert len(D)==21 and len({(x%L,y%L)for x,y in D})==21
if __name__=='__main__':
 geometry()
 rows=[]
 for T in [F(1,2),F(1),F(2),F(3)]:
  r=bounds(T);rows.append(r);print(public(r),flush=True)
 contr=[]
 for r in rows:
  for T in map(F,[3,4,5,8]):
   if F(r['T'])>=T:continue
   u=high(T);gap=F(r['uniform_L'])-u
   contr.append({'cold':r['T'],'hot':str(T),'chi0_cold_L':r['uniform_L'],'chi0_hot_U':str(u),'strict_gap':str(max(F(0),gap))})
 print('strict named same-hamiltonian contrasts',sum(F(x['strict_gap'])>0 for x in contr),'of',len(contr),flush=True)
 print('T4 classical bound',float(high(F(4))),flush=True)
 json.dump({'h':str(h),'cluster':pts,'bonds':E,'actual_sizes':[64,256],'simple_T4_U':'5/4','sharper_T4_U':str(high(F(4))),'rows':rows,'contrasts':contr},open('rows.json','w'),indent=2)
