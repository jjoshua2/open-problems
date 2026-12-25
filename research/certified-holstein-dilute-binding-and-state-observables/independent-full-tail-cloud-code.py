
from pathlib import Path
from fractions import Fraction as F
from itertools import product,combinations
from math import lcm,factorial,prod
import numpy as np,json
P=Path("qmbl_holstein_dilute_observables_verified")
def lower(path,ne):
 m=json.loads(path.read_text());M=m["M"];g=F(m["g"]);E=F(m["candidate"])
 Lx,Ly=(m["Lx"],m["Ly"])if ne==1 else (2,2);sites=list(product(range(Lx),range(Ly)));n=len(sites)
 # independent coordinates and weighted degree correction
 adj=[[]for _ in sites]
 for i,j in combinations(range(n),2):
  dx,dy=abs(sites[i][0]-sites[j][0]),abs(sites[i][1]-sites[j][1])
  if dx+dy==1:
   t=F(Lx,Lx-1)if dx else F(Ly,Ly-1);adj[i].append((j,t));adj[j].append((i,t))
 deg=[sum(t for _,t in a)-4 for a in adj];assert sum(deg)==0
 words=list(product(range(n),repeat=ne));ix={x:i for i,x in enumerate(words)}
 Ediag=[];hops=[];occup=[]
 for w in words:
  Ediag.append(sum(deg[i]for i in w));occ=[w.count(i)for i in range(n)];assert sum(occ)==ne
  occup.append(occ);hop={}
  for k,i in enumerate(w):
   for j,t in adj[i]:
    y=list(w);y[k]=j;z=ix[tuple(y)];hop[z]=hop.get(z,F(0))+t
  hops.append(hop)
 for k,hop in enumerate(hops):
  assert all(hops[j][k]==t for j,t in hop.items())
 A=np.load(path.with_suffix(".npy"),allow_pickle=False);assert A.shape==(len(words),(M+1)**n) and np.all(A>0)and np.all(np.isfinite(A))
 w=tuple(F(float(x))for x in A.flat);d=max(a.denominator for a in w);assert all(d%a.denominator==0 for a in w)
 q=np.array([int(a*d)for a in w],dtype=object).reshape(A.shape)
 den=lcm(E.denominator,g.denominator,(2*g*g).denominator,2,*[x.denominator for x in Ediag],*[t.denominator for h in hops for t in h.values()])
 strides=[(M+1)**(n-1-i)for i in range(n)]
 hopint=[[(j,int(t*den))for j,t in h.items()]for h in hops];diag=[int((a-E)*den)for a in Ediag];gg=int(g*den);G=int(2*g*g*den);half=den//2
 # explicitly test every independent boundary or first-tail configuration;
 # any higher occupation adds slope 1−occ/2>=0 per coordinate.
 low=None;cnt=0;tail=0
 for k in product(range(M+2),repeat=n):
  cl=tuple(min(x,M)for x in k);i=sum(a*b for a,b in zip(cl,strides));ph=sum(k)
  if max(k)>M:tail+=1
  for j,oc in enumerate(occup):
   val=q[j,i];r=(ph*den+diag[j])*val-sum(t*q[h,i]for h,t in hopint[j])
   for a,o in enumerate(oc):
    if not o:continue
    v=k[a];s=strides[a]
    if v<M:r-=o*gg*q[j,i+s]
    else:r-=o*G*val
    if 0<v<=M:r-=o*gg*v*q[j,i-s]
    elif v>M:r-=o*half*v*val
   assert r>=0,(path.name,k,j,r)
   if low is None or r*low[1]<low[0]*val:low=(r,val)
   cnt+=1
 print("ALT all explicit extended rows",path.name,ne,cnt,"tail configurations",tail,"floor",str(E),"min residual",str(F(int(low[0]),int(low[1])*den)),flush=True)
 return E
lb={}
for path in sorted(P.glob("Q_*.json")):
 m=json.loads(path.read_text());g=F(m["g"]);lb[(g,m["Lx"],m["Ly"])]=lower(path,1)
for path in sorted(P.glob("Q2_*.json")):
 m=json.loads(path.read_text());lb[(F(m["g"]),2,2,2)]=lower(path,2)
# Independent relative-cloud graph from absolute translation and local phonon operators.
dirs=[(1,0),(-1,0),(0,1),(0,-1)]
def actions(ph):
 # absolute electron anchor at origin, hop to a new coordinate, then recenter.
 for dx,dy in dirs:
  yield tuple((a-dx,b-dy,k)for a,b,k in ph),"hop"
 m={(a,b):k for a,b,k in ph};k=m.get((0,0),0)
 m[0,0]=k+1
 yield tuple(sorted((a,b,z)for (a,b),z in m.items())),"create"
 if k:
  if k==1:del m[0,0]
  else:m[0,0]=k-1
  yield tuple(sorted((a,b,z)for (a,b),z in m.items())),"annih"
def cloud(path):
 d=json.loads(path.read_text());g=F(d["g"]);D=d["D"];assert d["n"]==1
 words=[()];seen={():0};front=0
 for dep in range(D):
  end=len(words)
  for i in range(front,end):
   for z,_ in actions(words[i]):
    if z not in seen:seen[z]=len(words);words.append(z)
  front=end
 assert len(words)==d["basis_size"]==len(d["w"])==21456
 w=d["w"];assert all(type(a)==int and a>=0 for a in w)
 fac=[prod(factorial(k)for x,y,k in ph)for ph in words];L=lcm(*set(fac));norm=sum(a*a*(L//f)for a,f in zip(w,fac));assert norm>0
 K=0;V=0;Hnum=0;hop_count={};cre_count=0;vac_self=0
 from collections import Counter
 hop=Counter()
 for i,ph in enumerate(words):
  Hnum+=sum(k for x,y,k in ph)*w[i]*w[i]*(L//fac[i])
  for z,typ in actions(ph):
   j=seen.get(z)
   if j is None:continue
   if typ=="hop":assert fac[i]==fac[j];hop[i,j]+=1
   elif typ=="create":
    assert (ph,"annih") in set(actions(z));V-=2*w[i]*w[j]*(L//fac[i]);cre_count+=1
 for (i,j),v in hop.items():
  assert hop[j,i]==v
  if i<j:K-=2*v*w[i]*w[j]*(L//fac[i])
  elif i==j:assert i==0 and v==4;K-=v*w[i]*w[i]*(L//fac[i]);vac_self+=v
 assert vac_self==4
 E=F(K+Hnum,norm)+g*F(V,norm);up=F(-((-E*10**9)//1),10**9)
 print("ALT unordered relative cloud",path.name,"hops directed",sum(hop.values()),"creation links",cre_count,"radius",max(abs(x)+abs(y)for ph in words for x,y,k in ph),"upper",up,"exact",E,flush=True)
 return g,up
for path in sorted(P.glob("cloud_N1_D9_*.json")):
 g,u=cloud(path);L=max(lb[(g,2,2)],lb[(g,2,3)]);L2=min(2*lb[(g,2,2)],lb[(g,2,2,2)])
 assert L<=u and L2<=2*u and L>-4-g*g and L2>-8-4*g*g
 B=2*u-L2
 r=next(x for x in json.loads((P/"binding_intervals.json").read_text())if F(x["g"])==g)
 assert (L,u,L2,2*u,B)==tuple(F(r[k])for k in ("E1_lower","E1_upper","E2_lower","E2_upper","binding_upper"))
 print("ALT dilute bounds exact",g,L,u,L2,2*u,"binding [0,",B,"]",flush=True)
