import numpy as np, json, itertools as it, hashlib, base64,zlib, math,time
from fractions import Fraction as F
from collections import Counter,defaultdict
from pathlib import Path
t0=time.monotonic()
src=Path("J1J2__triangular_400_P_0.125.json").read_bytes()
assert hashlib.sha1(b"blob "+str(len(src)).encode()+b"\0"+src).hexdigest()=="783862ff87f7eb6c718546135f47cf6588de19a4"
# Independently enumerate edges by all unordered pairs and modular displacement.
nn={(1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1)}
nnn={(1,1),(2,-1),(1,-2),(-1,-1),(-2,1),(-1,2)}
def weight(d):return 8 if d in nn else 1 if d in nnn else 0
def edgen(w,h,periodic=False):
 E=[]
 for i,j in it.combinations(range(w*h),2):
  dx=j%w-i%w;dy=j//w-i//w
  if periodic:
   dx=(dx+w//2)%w-w//2;dy=(dy+h//2)%h-h//2
  wt=weight((dx,dy))
  if wt:E.append((i,j,wt))
 return E
I=edgen(4,5)
assert Counter(w for i,j,w in I)=={8:43,1:29}
Z=edgen(20,20,True)
assert Counter(w for i,j,w in Z)=={8:1200,1:1200}
def tag(i):return (i%20//4,i//20//5,i%4+4*(i//20%5))
groups=defaultdict(set);local=defaultdict(set);outside=Counter()
for i,j,w in Z:
 a,b,r=tag(i);c,d,s=tag(j)
 if a!=c:outside[w]+=1;continue
 if b==d:local[a,b].add((min(r,s),max(r,s),w));continue
 if (b+1)%4==d:groups[a,b].add((r,s,w))
 else:assert (d+1)%4==b;groups[a,d].add((s,r,w))
assert len(groups)==len(local)==20 and all(x==set(I) for x in local.values())
seam=sorted(groups[0,0]);assert all(x==set(seam) for x in groups.values())
assert Counter(w for _,_,w in seam)=={8:7,1:11} and outside=={8:200,1:400}
# independent descending basis and bit-reversal site convention
D=json.load(open("trial20.json"))
raw=zlib.decompress(base64.b64decode(D["half"]));assert hashlib.sha256(raw).hexdigest()==D["decoded_half_sha256"]
v=np.frombuffer(raw,dtype="<i2").astype(np.int64);v=np.concatenate((v,D["sgn"]*v[::-1]))
st=np.array(sorted((sum(1<<i for i in c) for c in it.combinations(range(20),10)),reverse=True),dtype=np.int64)
rev=np.zeros(len(st),np.int64)
for i in range(20):rev|=((st>>i)&1)<<(19-i)
p=np.zeros(1<<20,np.int64);p[rev]=v[::-1]
assert D["sgn"]==1 and np.max(np.abs(p))<=30000
aidx=np.arange(len(p),dtype=np.int64)
N=int(p@p);assert N==56067203402
masks=[1<<(19-i) for i in range(20)]
# Ladder basis Z,S+,S-, with exact scaled raw pair ZZ+2(PM+MP).
def act(x,i,s):
 mask=masks[i];bit=(aidx&mask)!=0
 if s==0:return x*(2*bit.astype(np.int64)-1)
 return x[aidx^mask]*(bit if s==1 else ~bit)
def H(x):
 out=np.zeros_like(x)
 for i,j,w in I:
  mask=masks[i]|masks[j];dif=((aidx&masks[i])!=0)^((aidx&masks[j])!=0)
  out+=w*((1-2*dif.astype(np.int64))*x+2*dif*x[aidx^mask])
 return out
e0=int(p@H(p));assert e0==-16975596626918
# Independent full integer norm guard for all local words and H.
hb=3*sum(w for _,_,w in I);assert hb*hb*N<2**63
L=[(-1,0)]+list(it.product(sorted({i for i,j,w in seam}),[0,1,-1]))
R=[(-1,0)]+list(it.product(sorted({j for i,j,w in seam}),[0,1,-1]))
def vec(l):return p if l[0]==-1 else act(p,*l)
A=[np.array([vec(l) for l in U]) for U in (L,R)]
# Exact independent vector dot, zero entries allowed; all products bounded by norm.
def matrix(X,Y):
 return np.array([[int(x@y) for y in Y] for x in X],dtype=object)
Gs=[matrix(x,x) for x in A];Hs=[matrix(x,[H(y) for y in x]) for x in A]
terms=[(L.index((i,s)),R.index((j,-s)),w*(1 if s==0 else 2)) for i,j,w in seam for s in (0,1,-1)]
def contr(X,Y):
 return sum(c*d*X[i,k]*Y[j,l] for i,j,c in terms for k,l,d in terms)
g=contr(*Gs);h=contr(Hs[0],Gs[1])+contr(Gs[0],Hs[1])
for i,j,w in seam:
 for s in (0,1,-1):
  h+=w*(1 if s==0 else 2)*contr(matrix(A[0],[act(y,i,s) for y in A[0]]),matrix(A[1],[act(y,j,-s) for y in A[1]]))
f=json.load(open("seam_rows.json"))[0]
assert f["G"]==[[N*N,0],[0,g]] and f["H"]==[[2*N*e0,g],[g,h]]
print("independent full integer ladder G/H PASS",g,h,"secs",time.monotonic()-t0,flush=True)
# Closing ring: four term labels e0=01, e1=12, e2=23,e3=30; bra V12, ket V01 V23,
# operator V30 in between. At each tile local word is evaluated explicitly using ladder adjoints.
labels=[(i,j,w) for i,j,w in seam]
T=[(i,s,j,-s,w*(1 if s==0 else 2)) for i,j,w in seam for s in (0,1,-1)]
# 0: <p|bottom(e3) top(e0)|p>, 1:<top(e1)p|bottom(e0)p>,
# 2:<bottom(e1)p|top(e2)p>, 3:<p|top(e3) bottom(e2)|p>.
# A factor on row e3,col e0; B row e0,col e1; C row e1,col e2; E row e2,col e3.
from functools import lru_cache
@lru_cache(None)
def gram(i,s,j,r):return int(vec((i,s))@vec((j,r)))
def outer(a,b,kind):
 i,s,j,r,w=a;k,u,l,v,z=b
 if kind==0:return gram(j,-r,k,u)*z
 if kind==1:return gram(k,u,j,r)*z
 if kind==2:return gram(j,r,k,u)*z
 if kind==3:return gram(k,-u,j,r)*z
M=[np.array([[outer(a,b,k) for b in T] for a in T],dtype=object) for k in range(4)]
cl=int(sum(np.diag(M[0]@M[1]@M[2]@M[3])))
chain=json.load(open("chain_rows.json"));assert F(cl,N**4)==F(chain["closure"])
g,h,e=F(g,N*N),F(h,N*N),F(e0,N)
Hmat=[[F(0)]*5 for _ in range(5)];Gdiag=[1,g,g,g,g*g]
Hmat[0][0]=4*e
for i in (1,2,3):
 Hmat[i][i]=h+2*e*g;Hmat[0][i]=Hmat[i][0]=g
Hmat[4][4]=2*h*g
Hmat[1][4]=Hmat[4][1]=Hmat[3][4]=Hmat[4][3]=g*g
Hmat[2][4]=Hmat[4][2]=F(cl,N**4)
assert [[F(x) for x in y] for y in chain["H"]]==Hmat
for row in chain["rows"]:
 q=row["coeff"];r=sum(q[i]*q[j]*Hmat[i][j] for i in range(len(q)) for j in range(len(q)));n=sum(q[i]**2*Gdiag[i] for i in range(len(q)))
 E=r/(n*32*80);assert E==F(row["site"]) and 1600*E==F(row["raw_official_total"])
 print("finite",row["k"],float(E))
print("closure PASS",F(cl,N**4),flush=True)
# explicit binomial path matching census, independent of recurrence
for row in json.load(open("matching_rows.json")):
 k=row["K"];l=F(row["lambda_exact"]);t=l*l*g
 z=sum(math.comb(k-j,j)*t**j for j in range(k//2+1));d=sum(j*math.comb(k-j,j)*t**j for j in range(k//2+1))
 E=(e+(h/g-2*e+2/l)*d/(k*z))/(640)
 assert E==F(row["site"]);print("matching",k,float(E))
lim=json.load(open("matching_limit.json"));l=F(lim["lambda_exact"]);r=1+4*l*l*g;lo=F(lim["sqrt_lower"]);assert lo*lo<=r<(lo+F(1,10**20))**2
assert h/g-2*e+2/l<0
d=(1-1/lo)/2;assert d==F(lim["density_lower"])
u=(e+(h/g-2*e+2/l)*d)/640
assert u==F(lim["upper"]);print("limit",float(u),"PASS",time.monotonic()-t0,flush=True)
