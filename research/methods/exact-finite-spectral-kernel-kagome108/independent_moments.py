from spectral_kernel import SpinGraph,Mode,moment_cap
from fractions import Fraction as F
from itertools import combinations,product
from collections import defaultdict,Counter
from math import lcm
from functools import reduce
import json,numpy as np
def comm(a,b):
 x,z=a;u,v=b
 if ((x&v).bit_count()+(z&u).bit_count())%2==0:return None
 w,t=x^u,z^v
 ph=((x&z).bit_count()+(u&v).bit_count()-(w&t).bit_count()+2*(z&u).bit_count())%4
 assert ph in (1,3)
 return (w,t),(2 if ph==1 else -2)
def word(a,b,i,j):
 x=(1<<a if i in (1,2)else 0)|(1<<b if j in (1,2)else 0)
 z=(1<<a if i in (2,3)else 0)|(1<<b if j in (2,3)else 0)
 return x,z
def calc(g,m):
 E=g.edges;wd=lcm(*(F(w).denominator for a,b,w in E));rd=lcm(*(F(s).denominator for s,v in m.components));N=g.n
 H=[(word(a,b,k,k),int(w*wd))for a,b,w in E for k in(1,2,3)]
 out=defaultdict(int)
 # Each component separately aggregate full inner polynomial, then outer. Signed weights explicit.
 for s,f in m.components:
  scale=int(s*rd)
  if not scale:continue
  C=[(word(a,b,k,l),int(w*wd)*(f[a]-f[b])*sig)for a,b,w in E for k,l,sig in[(2,1,1),(1,2,-1)]if f[a]!=f[b]]
  B=defaultdict(int)
  for a,u in H:
   for b,v in C:
    t=comm(a,b)
    if t:B[t[0]]+=t[1]*u*v
  B={k:v for k,v in B.items()if v}
  for a,u in C:
   for b,v in B.items():
    t=comm(a,b)
    if t:out[t[0]]-=scale*t[1]*u*v
 out={k:v for k,v in out.items()if v}
 res,words=moment_cap(g,m,True)
 def tobits(word):
  x=z=0
  for i,k in word:
   if k in (1,2):x|=1<<i
   if k in (2,3):z|=1<<i
  return x,z
 assert out=={tobits(k):v for k,v in words.items()}
 assert F(res['cap'])==F(sum(abs(v)for v in out.values()),64*N*wd**3*rd)
 return res,out
def root3(cls):return Mode(((F(1,4),tuple((2,-1,-1)[x%3]for x in cls)),(F(3,4),tuple((0,1,-1)[x%3]for x in cls))))
for L in (8,12):
 pts=list(product(range(L),repeat=2));E=[]
 for i,j in combinations(range(len(pts)),2):
  x,y=pts[i];u,v=pts[j];a=(x-u)%L;b=(y-v)%L
  if L==8:
   d=min(a,L-a);e=min(b,L-b);t=0 if d+e==1 else 1 if d==e==1 else -1
   if t>=0:E.append((i,j,t))
  elif (a,b)in {(u%L,v%L)for u,v in ((1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1))}:E.append((i,j,0))
 for j in ([F(2,5),F(1)]if L==8 else [F(1)]):
  g=SpinGraph(len(pts),tuple((a,b,j if t else F(1))for a,b,t in E))
  modes=[('Q',Mode(((F(1),tuple((-1)**(x+y)for x,y in pts)),))),('stripe',Mode(((F(1),tuple((-1)**x for x,y in pts)),)))]if L==8 else [('K',root3([x-y for x,y in pts])),('M',Mode(((F(1),tuple((-1)**x for x,y in pts)),)))]
  for name,m in modes:
   r,_=calc(g,m);print('alternate all global words',L,j,name,r['cap'],flush=True)
# independent doubled-coordinate kagome nearest metric and actual automorphisms.
pts=list(product(range(6),range(6),range(3)));xy=[(2*x+(s==1),2*y+(s==2))for x,y,s in pts];idx={p:i for i,p in enumerate(xy)}
E=[]
for a,b in combinations(range(len(pts)),2):
 x,y=xy[a];u,v=xy[b]
 if any((x-u+12*i)**2+(y-v+12*j)**2+(x-u+12*i)*(y-v+12*j)==1 for i,j in product((-1,0,1),repeat=2)):E.append((a,b))
assert len(E)==216 and set(Counter(i for e in E for i in e).values())=={4}
Eset=set(E)
maps=[]
for f in (lambda x,y:(x+2,y),lambda x,y:(x,y+2),lambda x,y:(-x-y+1,x),lambda x,y:(-x,-y)):
 p=[idx[tuple(z%12 for z in f(x,y))]for x,y in xy];assert len(set(p))==108 and {tuple(sorted((p[a],p[b])))for a,b in E}==Eset;maps.append(p)
O={E[0]}
while True:
 P=O|{tuple(sorted((p[a],p[b])))for a,b in O for p in maps}
 if P==O:break
 O=P
assert O==Eset
M=[]
for x,y in product(range(0,6,2),range(6)):
 a,b,c=(idx[2*x,2*y],idx[2*x+1,2*y],idx[2*x,2*y+1]);d,e,f=(idx[2*x+2,2*y],idx[2*x+3,2*y],idx[2*x+2,2*y+1])
 M.extend([tuple(sorted((d,b))),tuple(sorted((a,c))),tuple(sorted((e,f)))])
assert set(M)<=Eset and len(M)==54 and len({i for e in M for i in e})==108
g=SpinGraph(108,tuple((a,b,F(1))for a,b in E));res=json.load(open('results.json'))
for name,cls in [('Gamma_color',[(0,2,1)[s]for x,y,s in pts]),('K_color',[x-y+(0,2,1)[s]for x,y,s in pts]),('K_uniform',[x-y for x,y,s in pts])]:
 m=root3(cls);r,_=calc(g,m)
 assert r=={k:v for k,v in res['heldout']['moments'][name].items()if k!='F_per_e'} or json.loads(json.dumps(r))=={k:v for k,v in res['heldout']['moments'][name].items()if k!='F_per_e'}
 assert Counter(x%3 for x in cls)=={0:36,1:36,2:36}
 act=sum(cls[a]%3!=cls[b]%3 for a,b in E);assert act==(108 if name=='K_uniform'else 216)
 print('alternate kagome literal graph+all words',name,r['cap'],flush=True)
# New heldout signed rational coupling and multiple weighted real channels. Full exact dense matrix comparison via real iY.
g=SpinGraph(5,((0,1,F(-2,3)),(0,4,F(1,2)),(1,2,F(5,7)),(2,3,F(-3,5)),(1,4,F(2,11))))
m=Mode(((F(2,5),(1,3,-2,0,1)),(F(3,11),(0,-1,2,4,-3)),(F(0),(7,6,5,4,3))))
r,out=calc(g,m);wd=lcm(*(w.denominator for a,b,w in g.edges));rd=lcm(*(s.denominator for s,v in m.components))
X=np.array([[0,1],[1,0]],dtype=np.int64);Y=np.array([[0,-1],[1,0]],dtype=np.int64);Z=np.diag([1,-1]).astype(np.int64);I=np.eye(2,dtype=np.int64)
def pauli(t):
 x,z=t;M=np.ones((1,1),np.int64);y=0
 for i in range(5):
  a,b=(x>>i)&1,(z>>i)&1
  A=Y if a and b else X if a else Z if b else I;y+=a and b;M=np.kron(M,A)
 assert y%2==0
 return M*((-1)**(y//2))
def emb(a,i,b,j):
 M=np.ones((1,1),np.int64)
 for k in range(5):M=np.kron(M,a if k==i else b if k==j else I)
 return M
H=sum(int(w*wd)*(emb(X,a,X,b)-emb(Y,a,Y,b)+emb(Z,a,Z,b))for a,b,w in g.edges)
M=np.zeros_like(H)
for s,f in m.components:
 C=sum(int(w*wd)*(f[a]-f[b])*(emb(Y,a,X,b)-emb(X,a,Y,b))for a,b,w in g.edges)
 inner=H@C-C@H;M-=int(s*rd)*(C@inner-inner@C)
assert np.array_equal(M,sum(v*pauli(t)for t,v in out.items()))
assert np.array_equal(M,M.T)
perm=(3,1,4,0,2);g2=SpinGraph(5,tuple((min(perm[a],perm[b]),max(perm[a],perm[b]),w)for a,b,w in g.edges));m2=Mode(tuple((s,tuple(v[perm.index(i)]for i in range(5)))for s,v in m.components));assert moment_cap(g,m)['cap']==moment_cap(g2,m2)['cap']
print('heldout signed rational multi-component exact dense operator and relabel PASS',r['cap'])
