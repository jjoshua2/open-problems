ANCHOR={"8":"-46437144765303503770166096478749893656425875404/1200187357718503033125847703207670732349875625","14":"-669343951241474188371074371500882859532047242959173261724379339361739355964865348601416526222033760428186354904048252437348060793749309464111/18223210463737967497806285783592992357483327932694153958059011774058188029686693683923831048252714320336414607130883139247729799158359959633"}
import math,numpy as np,json
from itertools import combinations,product
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import eigsh
from fractions import Fraction as F
U={int(k):float(F(v))for k,v in ANCHOR.items()}
SCALE=10**14
def ring(J):
 E=[];q=[]
 for n in range(9):
  S=[sum(1<<i for i in c)for c in combinations(range(8),n)];ix={x:i for i,x in enumerate(S)}
  H=np.zeros((len(S),len(S)))
  for i,b in enumerate(S):
   for x in range(8):
    y=(x+1)%8;a=(b>>x)&1;d=(b>>y)&1
    if a and d:H[i,i]-=J/2
    if a!=d:H[i,ix[b^(1<<x)^(1<<y)]]-=1
  e,V=np.linalg.eigh(H);v=np.abs(V[:,0]);v/=v.max();E.append(e[0]);q.append([max(1,int(round(x*SCALE)))for x in v])
 return E,q
def dp(E,num):
 v={0:0}
 for j in range(num):v={k:min(v[k-n]+E[n]for n in range(9)if k-n in v)for k in range(0,(j+1)*8+1)}
 return v
def comps(h,k):
 if k==1:yield (h,);return
 for a in range(h+1):
  for b in comps(h-a,k-1):yield(a,)+b
ringw=[];witness=[]
for h,J in [(8,.4),(14,.2)]:
 E,rw=ring(J);ringw.append(dict(h=h,q=rw))
 for mode,links,k,ncol in [('checker',[(0,1,4)],2,0),('stripe',[(0,1,2)],2,4),('joint',[(0,1,2),(0,2,2),(1,3,2),(2,3,2)],4,0),('qpi2',[(0,1,1),(1,2,1),(2,3,1),(3,0,1)],4,2)]:
  V=list(comps(h,k));ix={v:i for i,v in enumerate(V)};A=[];B=[];C=[];diag=[];moves=[];m=[];fac=[];d=dp(E,ncol)if ncol else None
  for v in V:
   i=ix[v];diag.append((sum(d[r]for r in v) if d else 0)-J*(320-9*h)/4)
   mm=(v[0]-v[1])**2 if k==2 else (4*sum(w*w for w in v)-h*h if mode=='joint'else(v[0]-v[2])**2+(v[1]-v[3])**2)
   m.append(mm);fac.append(math.sqrt(math.factorial(h)/math.prod(math.factorial(w)for w in v)))
   rr=[]
   for a,b,z in links:
    jj=[] 
    for x,y in [(a,b),(b,a)]:
     if v[x]==0:jj.append(None);continue
     w=list(v);w[x]-=1;w[y]+=1
     A.append(i);B.append(ix[tuple(w)]);C.append(-z*math.sqrt(v[x]*(v[y]+1)));jj.append(ix[tuple(w)])
    rr.append((a,b,z,*jj))
   moves.append(rr)
  H=coo_matrix((C,(A,B)),shape=(len(V),len(V))).tocsr();ds=np.array(diag);ms=np.array(m);fac=np.array(fac)
  best=(1e30,None,None)
  for l0 in np.geomspace(.002,8,120):
   l=F(round(l0*10000),10000);lam=float(l)
   if lam==0:continue
   en,vec=eigsh(H+diags(ds-lam*ms),k=1,which='SA',v0=np.ones(len(V)),tol=1e-10)
   v=np.abs(vec[:,0])/fac;v/=max(v);w=[max(1,int(round(x*SCALE)))for x in v];v=np.array(w,dtype=float)
   low=1e99
   for i,rr in enumerate(moves):
    x=ds[i]-lam*ms[i]
    for a,b,z,jj,kk in rr:
     ra=v[jj]/v[i] if jj is not None else 0;rb=v[kk]/v[i]if kk is not None else 0
     x-=z*(V[i][a]*ra+V[i][b]*rb)
     x+=z*min(V[i][a],V[i][b])*min(0,ra+rb-J/2)
    low=min(low,x)
   val=(U[h]-low)/lam
   if val<best[0]:best=(val,l,w)
  normal=(3 if mode=='joint'else 1)*h*h
  print(h,mode,"best normalized",best[0]/normal,"lambda",best[1],"minw",min(best[2]),flush=True)
  witness.append(dict(h=h,mode=mode,lam=str(best[1]),w=best[2]))
print("WITNESSES",json.dumps(dict(ring=ringw,mode=witness),separators=(',',':')))
