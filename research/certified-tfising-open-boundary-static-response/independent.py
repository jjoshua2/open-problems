import sys,base64,zlib,hashlib,json,math,itertools
raw=zlib.decompress(base64.b64decode("".join(s.strip()for s in sys.stdin if s.strip()!="END")))
assert hashlib.sha256(raw).hexdigest()=="dfa9c61b0ece2aaed37b7aa2d334e3dfe7853cb9f74dffa10bb54f2f05a5d69d" and len(raw)==851249
SRC=json.loads(raw);print("raw rows SHA/bytes PASS",flush=True)
# Full author replay without writes.
import io,builtins
orig=builtins.open;buf=io.StringIO()
def fake(p,*a,**k):
 if p=="rows.json" and a and a[0]=="w":return buf
 return orig(p,*a,**k)
builtins.open=fake
exec("from fractions import Fraction as F\nfrom itertools import product\nfrom math import factorial,ceil\nfrom collections import defaultdict\nfrom functools import lru_cache\nimport numpy as np,json\npts=list(product(range(2),range(3)));n=len(pts);d=1<<n\nE=[(i,j)for i,p in enumerate(pts)for j,r in enumerate(pts)if i<j and abs(p[0]-r[0])+abs(p[1]-r[1])==1]\nassert len(E)==7\nz=np.array([[1-2*(t>>i&1)for i in range(n)]for t in range(d)],dtype=object)\nflips=[np.array([t^(1<<i)for t in range(d)])for i in range(n)]\njs=[pts.index((0,0)),pts.index((0,1))]\ndef local(h,T):\n q=h.denominator;hn=h.numerator\n diag=q*sum(z[:,i]*z[:,j]for i,j in E)\n def left(A):\n  out=diag[:,None]*A\n  for idx in flips:out+=hn*A[idx,:]\n  return out\n beta=1/T;B=F(len(E))+h*n;v=beta*B;eb=F(3)**ceil(v)\n M=1\n while True:\n  remZ=eb*v**(M+1)/factorial(M+1);remC=beta*eb*v**M/factorial(M)\n  if max(remZ,remC)<F(1,10**18):break\n  M+=1\n x=beta/q;a,b=x.numerator,x.denominator;den=b**M*factorial(M)\n w=[a**k*b**(M-k)*(factorial(M)//factorial(k))for k in range(M+1)]\n A=np.eye(d,dtype=object);Bs=[np.zeros((d,d),dtype=object)for _ in js]\n Z=w[0]*d;C=[[0]*n for _ in js]\n for k in range(1,M+1):\n  Bs=[left(Bb)+z[:,j,None]*A for j,Bb in zip(js,Bs)]\n  A=left(A);Z+=w[k]*sum(np.diag(A))\n  for k0,Bb in enumerate(Bs):\n   dd=np.diag(Bb)\n   for i in range(n):C[k0][i]+=w[k]*sum(dd*z[:,i])\n Z=F(int(Z),den*d);assert Z>remZ\n out=[];L={};U={}\n for j,row in zip(js,C):\n  for i,rr in enumerate(row):\n   v=F(q*int(rr),den*d);corners=[a/b for a in(v-remC,v+remC)for b in(Z-remZ,Z+remZ)]\n   l,u=min(corners),max(corners)\n   out.append({'source_pair':[i,j],'L':str(l),'U':str(u)})\n   # literal D2 reflections and Duhamel symmetry cover all 36 ordered local entries.\n   for rx,ry in product([0,1],repeat=2):\n    def act(k):\n     x,y=pts[k];return pts.index((1-x if rx else x,2-y if ry else y))\n    for a,b in[(act(i),act(j)),(act(j),act(i))]:\n     L[a,b]=max(L.get((a,b),F(0)),l);U[a,b]=min(U.get((a,b),beta),u)\n assert len(L)==len(U)==36 and all(0<=L[k]<=U[k]for k in L)\n return {'h':str(h),'T':str(T),'M':M,'normB':str(B),'RZ':str(remZ),'RC':str(remC),'local_representative':out,'local_matrix_L':[[str(L[i,j])for j in range(n)]for i in range(n)]},L\ndef site(Lsize,origin,C):\n best={};emb=0\n for swap,sx,sy,j in product([0,1],[-1,1],[-1,1],range(n)):\n  def off(p):x,y=p;return (sx*(y if swap else x),sy*(x if swap else y))\n  jx,jy=off(pts[j]);p=[(origin[0]+off(k)[0]-jx,origin[1]+off(k)[1]-jy)for k in pts]\n  if any(not(0<=x<Lsize and 0<=y<Lsize)for x,y in p):continue\n  emb+=1;assert len(set(p))==6 and p[j]==origin\n  assert {(i,k)for i in range(6)for k in range(i+1,6)if sum(abs(p[i][a]-p[k][a])for a in (0,1))==1}==set(E)\n  for i,t in enumerate(p):best[t]=max(best.get(t,F(0)),C[i,j])\n # unique actual target site per sum, positive omitted correlations.\n return sum(best.values()),len(best),emb,{str(k):str(v)for k,v in sorted(best.items())}\ndef adj(L):\n A=[]\n for i in range(L*L):\n  x,y=divmod(i,L);A.append([a*L+b for a,b in [(x+1,y),(x-1,y),(x,y+1),(x,y-1)]if 0<=a<L and 0<=b<L])\n assert sum(map(len,A))==4*L*(L-1)\n return A\n@lru_cache(None)\ndef pathcounts(L,origin):\n A=adj(L);i=origin[0]*L+origin[1]\n # exact simple paths through length12; continuation has <=3 choices per step.\n M=12;s=[0]*(M+1)\n def walk(i,mask,k):\n  s[k]+=1\n  if k<M:\n   for j in A[i]:\n    if not mask>>j&1:walk(j,mask|(1<<j),k+1)\n walk(i,1<<i,0)\n # alternate longer nonbacktracking prefix count, includes all simple paths and more.\n M=64;r=[1];D={(i,j):1 for j in A[i]}\n for k in range(1,M+1):\n  r.append(sum(D.values()))\n  if k<M:\n   Fd=defaultdict(int)\n   for (a,b),c in D.items():\n    for j in A[b]:\n     if j!=a:Fd[b,j]+=c\n   D=Fd\n assert s[0]==r[0]==1 and s[1]==r[1]==len(A[i]) and all(a<=b for a,b in zip(s,r))\n return s,r\ndef upper(L,origin,T):\n x=2/T;assert x<18\n e=sum(x**k/F(factorial(k))for k in range(17))+(x**17/F(factorial(17)))/(1-x/18)\n t=(e-1)/(e+1);assert 3*t<1\n def sumub(v):\n  return (sum(c*t**k for k,c in enumerate(v))+v[-1]*t**(len(v)-1)*3*t/(1-3*t))/T\n s,r=pathcounts(L,origin)\n return min(sumub(s),sumub(r)),sumub(s),sumub(r),t\nif __name__=='__main__':\n localrows=[];rows=[];contr=[]\n for h,T in product(map(F,[2,3,'3.5',4]),map(F,[4,5,6])):\n  data,C=local(h,T);localrows.append(data)\n  for L in [11,21]:\n   sites={'center':(L//2,L//2),'edge':(0,L//2),'corner':(0,0)}\n   data={}\n   for k,p in sites.items():\n    l,points,emb,details=site(L,p,C);u,sa,nb,t=upper(L,p,T)\n    assert l<=u\n    data[k]={'L':str(l),'U':str(u),'simple_U':str(sa),'nb_U':str(nb),'targets':points,'embedding_count':emb,'target_L':details,'path_prefixes':[list(x)for x in pathcounts(L,p)]}\n    print('site',L,h,T,k,float(l),float(u),flush=True)\n   rows.append({'L':L,'h':str(h),'T':str(T),'sites':data})\n   for a,b in [('center','corner'),('edge','corner'),('center','edge')]:\n    gap=F(data[a]['L'])-F(data[b]['U'])\n    contr.append({'L':L,'h':str(h),'T':str(T),'A':a,'B':b,'gap':str(max(F(0),gap)),'strict':gap>0})\n print('strict contrasts',sum(x['strict']for x in contr),'of',len(contr),'groups',[(a,b,sum(x['strict']and x['A']==a and x['B']==b for x in contr))for a,b in [('center','corner'),('edge','corner'),('center','edge')]],flush=True)\n json.dump({'local':localrows,'rows':rows,'contrasts':contr},open('rows.json','w'),indent=2)\n",{"__name__":"__main__"})
builtins.open=orig
assert buf.getvalue().encode()==raw
print("full author byte-identical replay PASS",flush=True)
# independent right recurrence, all6 source indices, y-major local basis.
from fractions import Fraction as F
from math import factorial,ceil
from collections import defaultdict
from functools import lru_cache
import numpy as np
P=[(x,y)for y in range(3)for x in range(2)]
PS=[(x,y)for x in range(2)for y in range(3)]
I={p:i for i,p in enumerate(P)}
E=[(i,j)for i,p in enumerate(P)for j,q in enumerate(P) if j>i and abs(p[0]-q[0])+abs(p[1]-q[1])==1]
assert len(E)==7
N=64
z=np.array([[1-2*(s>>i&1)for s in range(N)]for i in range(6)],dtype=object)
flips=[np.array([s^(1<<i)for s in range(N)])for i in range(6)]
def local(h,T,data):
 q=h.denominator;hn=h.numerator
 diag=q*sum(z[i]*z[j]for i,j in E)
 def right(A):
  out=A*diag[None,:]
  for k in flips:out+=hn*A[:,k]
  return out
 beta=1/T;v=beta*(F(7)+6*h);M=data["M"];eb=F(3)**ceil(v)
 remZ=eb*v**(M+1)/factorial(M+1);remC=beta*eb*v**M/factorial(M)
 assert remZ==F(data["RZ"]) and remC==F(data["RC"]) and max(remZ,remC)<F(1,10**18)
 x=beta/q;a,b=x.numerator,x.denominator;den=b**M*factorial(M)
 w=[a**k*b**(M-k)*(factorial(M)//factorial(k))for k in range(M+1)]
 Pm=np.eye(N,dtype=object);Bm=[np.zeros((N,N),dtype=object)for i in range(6)]
 Z=w[0]*N;C=[[0]*6 for _ in range(6)]
 for m in range(1,M+1):
  # right recurrence B_{m+1}=B_m A+P_m Z_j, different multiplication orientation.
  Bm=[right(B)+Pm*z[j][None,:]for j,B in enumerate(Bm)];Pm=right(Pm)
  Z+=w[m]*sum(np.diag(Pm))
  for j,B in enumerate(Bm):
   D=np.diag(B)
   for i in range(6):C[i][j]+=w[m]*sum(D*z[i])
 assert C==list(map(list,zip(*C)))
 Z=F(int(Z),den*N);assert Z-remZ>0
 out={}
 for i,j in itertools.product(range(6),repeat=2):
  a=F(q*int(C[i][j]),den*N)
  r=[x/y for x,y in itertools.product([a-remC,a+remC],[Z-remZ,Z+remZ])]
  out[P[i],P[j]]=(max(F(0),min(r)),min(beta,max(r)))
 for row in data["local_representative"]:
  i,j=row["source_pair"];L,U=out[PS[i],PS[j]]
  assert L==max(F(0),F(row["L"])) and U==min(beta,F(row["U"]))
 assert [[str(out[p,q][0])for q in PS]for p in PS]==data["local_matrix_L"]
 return out
def rectangles(L,o,C):
 best={};count=0
 for a,b in [(2,3),(3,2)]:
  for x in range(L-a+1):
   for y in range(L-b+1):
    if not(x<=o[0]<x+a and y<=o[1]<y+b):continue
    count+=1
    def p(u,v):return (u-x,v-y)if a==2 else(v-y,u-x)
    for u in range(x,x+a):
     for v in range(y,y+b):
      best[(u,v)]=max(best.get((u,v),F(0)),C[p(u,v),p(*o)][0])
 return sum(best.values()),best,count*4
@lru_cache(None)
def walks(L,o):
 dirs=[(1,0),(-1,0),(0,1),(0,-1)]
 def neigh(p):return [(p[0]+a,p[1]+b)for a,b in dirs if 0<=p[0]+a<L and 0<=p[1]+b<L]
 # coordinate set recursion independent of bit masks.
 cnt=[0]*13;seen={o}
 def walk(p,k):
  cnt[k]+=1
  if k==12:return
  for q in neigh(p):
   if q in seen:continue
   seen.add(q);walk(q,k+1);seen.remove(q)
 walk(o,0)
 # independent DP on arrival site and incoming direction.
 dp={(o,None):1};nb=[1]
 for k in range(64):
  nd=defaultdict(int)
  for (p,d),c in dp.items():
   for q in neigh(p):
    e=(q[0]-p[0],q[1]-p[1])
    if d is not None and e==(-d[0],-d[1]):continue
    nd[q,e]+=c
  dp=nd;nb.append(sum(dp.values()))
 return cnt,nb
def pathU(count,T):
 x=F(2,T);a=F(1);s=a
 for i in range(1,17):a=a*x/i;s+=a
 eup=s+a*x/17/(1-x/18)
 t=(eup-1)/(eup+1);assert 0<3*t<1
 return (sum(n*t**k for k,n in enumerate(count))+count[-1]*t**(len(count)-1)*(3*t)/(1-3*t))/T
Cmap={}
for data in SRC["local"]:
 h,T=F(data["h"]),F(data["T"]);Cmap[h,T]=local(h,T,data)
 print("independent local",h,T,"all36 exact",flush=True)
contr=[];cnt=defaultdict(int)
for row in SRC["rows"]:
 L,h,T=row["L"],F(row["h"]),F(row["T"]);C=Cmap[h,T];sites=dict(center=(L//2,L//2),edge=(0,L//2),corner=(0,0))
 for k,o in sites.items():
  d=row["sites"][k];lo,targets,count=rectangles(L,o,C)
  assert str(lo)==d["L"] and count==d["embedding_count"] and len(targets)==d["targets"] and {str(k):str(v)for k,v in targets.items()}==d["target_L"]
  s,r=walks(L,o);assert [s,r]==d["path_prefixes"]
  U1,U2=pathU(s,T),pathU(r,T)
  assert str(U1)==d["simple_U"] and str(U2)==d["nb_U"] and str(min(U1,U2))==d["U"]
 for a,b in [("center","corner"),("edge","corner"),("center","edge")]:
  gap=F(row["sites"][a]["L"])-F(row["sites"][b]["U"])
  contr.append({"L":L,"h":str(h),"T":str(T),"A":a,"B":b,"gap":str(max(F(0),gap)),"strict":gap>0});cnt[a,b]+=gap>0
assert contr==SRC["contrasts"]
print("independent all72 intervals+72 contrasts exact",dict(cnt),"nonwins",72-sum(cnt.values()),flush=True)
