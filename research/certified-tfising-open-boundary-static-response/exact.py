from fractions import Fraction as F
from itertools import product
from math import factorial,ceil
from collections import defaultdict
from functools import lru_cache
import numpy as np,json
pts=list(product(range(2),range(3)));n=len(pts);d=1<<n
E=[(i,j)for i,p in enumerate(pts)for j,r in enumerate(pts)if i<j and abs(p[0]-r[0])+abs(p[1]-r[1])==1]
assert len(E)==7
z=np.array([[1-2*(t>>i&1)for i in range(n)]for t in range(d)],dtype=object)
flips=[np.array([t^(1<<i)for t in range(d)])for i in range(n)]
js=[pts.index((0,0)),pts.index((0,1))]
def local(h,T):
 q=h.denominator;hn=h.numerator
 diag=q*sum(z[:,i]*z[:,j]for i,j in E)
 def left(A):
  out=diag[:,None]*A
  for idx in flips:out+=hn*A[idx,:]
  return out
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
  Bs=[left(Bb)+z[:,j,None]*A for j,Bb in zip(js,Bs)]
  A=left(A);Z+=w[k]*sum(np.diag(A))
  for k0,Bb in enumerate(Bs):
   dd=np.diag(Bb)
   for i in range(n):C[k0][i]+=w[k]*sum(dd*z[:,i])
 Z=F(int(Z),den*d);assert Z>remZ
 out=[];L={};U={}
 for j,row in zip(js,C):
  for i,rr in enumerate(row):
   v=F(q*int(rr),den*d);corners=[a/b for a in(v-remC,v+remC)for b in(Z-remZ,Z+remZ)]
   l,u=min(corners),max(corners)
   out.append({'source_pair':[i,j],'L':str(l),'U':str(u)})
   # literal D2 reflections and Duhamel symmetry cover all 36 ordered local entries.
   for rx,ry in product([0,1],repeat=2):
    def act(k):
     x,y=pts[k];return pts.index((1-x if rx else x,2-y if ry else y))
    for a,b in[(act(i),act(j)),(act(j),act(i))]:
     L[a,b]=max(L.get((a,b),F(0)),l);U[a,b]=min(U.get((a,b),beta),u)
 assert len(L)==len(U)==36 and all(0<=L[k]<=U[k]for k in L)
 return {'h':str(h),'T':str(T),'M':M,'normB':str(B),'RZ':str(remZ),'RC':str(remC),'local_representative':out,'local_matrix_L':[[str(L[i,j])for j in range(n)]for i in range(n)]},L
def site(Lsize,origin,C):
 best={};emb=0
 for swap,sx,sy,j in product([0,1],[-1,1],[-1,1],range(n)):
  def off(p):x,y=p;return (sx*(y if swap else x),sy*(x if swap else y))
  jx,jy=off(pts[j]);p=[(origin[0]+off(k)[0]-jx,origin[1]+off(k)[1]-jy)for k in pts]
  if any(not(0<=x<Lsize and 0<=y<Lsize)for x,y in p):continue
  emb+=1;assert len(set(p))==6 and p[j]==origin
  assert {(i,k)for i in range(6)for k in range(i+1,6)if sum(abs(p[i][a]-p[k][a])for a in (0,1))==1}==set(E)
  for i,t in enumerate(p):best[t]=max(best.get(t,F(0)),C[i,j])
 # unique actual target site per sum, positive omitted correlations.
 return sum(best.values()),len(best),emb,{str(k):str(v)for k,v in sorted(best.items())}
def adj(L):
 A=[]
 for i in range(L*L):
  x,y=divmod(i,L);A.append([a*L+b for a,b in [(x+1,y),(x-1,y),(x,y+1),(x,y-1)]if 0<=a<L and 0<=b<L])
 assert sum(map(len,A))==4*L*(L-1)
 return A
@lru_cache(None)
def pathcounts(L,origin):
 A=adj(L);i=origin[0]*L+origin[1]
 # exact simple paths through length12; continuation has <=3 choices per step.
 M=12;s=[0]*(M+1)
 def walk(i,mask,k):
  s[k]+=1
  if k<M:
   for j in A[i]:
    if not mask>>j&1:walk(j,mask|(1<<j),k+1)
 walk(i,1<<i,0)
 # alternate longer nonbacktracking prefix count, includes all simple paths and more.
 M=64;r=[1];D={(i,j):1 for j in A[i]}
 for k in range(1,M+1):
  r.append(sum(D.values()))
  if k<M:
   Fd=defaultdict(int)
   for (a,b),c in D.items():
    for j in A[b]:
     if j!=a:Fd[b,j]+=c
   D=Fd
 assert s[0]==r[0]==1 and s[1]==r[1]==len(A[i]) and all(a<=b for a,b in zip(s,r))
 return s,r
def upper(L,origin,T):
 x=2/T;assert x<18
 e=sum(x**k/F(factorial(k))for k in range(17))+(x**17/F(factorial(17)))/(1-x/18)
 t=(e-1)/(e+1);assert 3*t<1
 def sumub(v):
  return (sum(c*t**k for k,c in enumerate(v))+v[-1]*t**(len(v)-1)*3*t/(1-3*t))/T
 s,r=pathcounts(L,origin)
 return min(sumub(s),sumub(r)),sumub(s),sumub(r),t
if __name__=='__main__':
 localrows=[];rows=[];contr=[]
 for h,T in product(map(F,[2,3,'3.5',4]),map(F,[4,5,6])):
  data,C=local(h,T);localrows.append(data)
  for L in [11,21]:
   sites={'center':(L//2,L//2),'edge':(0,L//2),'corner':(0,0)}
   data={}
   for k,p in sites.items():
    l,points,emb,details=site(L,p,C);u,sa,nb,t=upper(L,p,T)
    assert l<=u
    data[k]={'L':str(l),'U':str(u),'simple_U':str(sa),'nb_U':str(nb),'targets':points,'embedding_count':emb,'target_L':details,'path_prefixes':[list(x)for x in pathcounts(L,p)]}
    print('site',L,h,T,k,float(l),float(u),flush=True)
   rows.append({'L':L,'h':str(h),'T':str(T),'sites':data})
   for a,b in [('center','corner'),('edge','corner'),('center','edge')]:
    gap=F(data[a]['L'])-F(data[b]['U'])
    contr.append({'L':L,'h':str(h),'T':str(T),'A':a,'B':b,'gap':str(max(F(0),gap)),'strict':gap>0})
 print('strict contrasts',sum(x['strict']for x in contr),'of',len(contr),'groups',[(a,b,sum(x['strict']and x['A']==a and x['B']==b for x in contr))for a,b in [('center','corner'),('edge','corner'),('center','edge')]],flush=True)
 json.dump({'local':localrows,'rows':rows,'contrasts':contr},open('rows.json','w'),indent=2)
