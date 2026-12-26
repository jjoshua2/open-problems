import sys
sys.path.insert(0,'../qmbl_spectral_kernel')
from spectral_kernel import *
from tests import kagome,root3
from collections import defaultdict,Counter
from fractions import Fraction as F
pts,g=kagome();N=g.n
G=root3((0,2,1)[s]for x,y,s in pts);K=root3(x-y+(0,2,1)[s]for x,y,s in pts)
a,A=moment_cap(g,G,True);b,B=moment_cap(g,K,True);assert a['den']==b['den']
D={p:A.get(p,0)-B.get(p,0)for p in set(A)|set(B)};D={p:c for p,c in D.items()if c};den=a['den']
print('D words/triangle cap',len(D),F(sum(abs(x)for x in D.values()),den),'support counts',Counter(len(p)for p in D),flush=True)
h={((i,t),(j,t)):1 for i,j,w in g.edges for t in (1,2,3)}
def mul(a,b):
 x=dict(a);phase=0
 for i,j in b:
  k=x.get(i,0)
  if not k:x[i]=j
  elif k==j:del x[i]
  else:phase+=(1 if (k,j) in ((1,2),(2,3),(3,1))else 3);x[i]=6-k-j
 return tuple(sorted(x.items())),phase%4
def dot(a,b):return sum(c*b.get(p,0)for p,c in a.items())
print('Tr D',D.get((),0),'Tr H D',F(dot(D,h),4*den),flush=True)
h2=defaultdict(int)
for p,c in h.items():
 for q,d in h.items():
  v,ph=mul(p,q)
  if ph%2==0:h2[v]+=c*d*(1 if ph==0 else -1)
print('Tr H² D',F(dot(D,h2),16*den),'h2 support',len(h2),flush=True)
# Save compact actual difference group counts and traces.
L=6;xy=[(2*x+(s==1),2*y+(s==2))for x,y,s in pts];ii={p:i for i,p in enumerate(xy)}
maps=[]
for fn in (lambda x,y:(x+2,y),lambda x,y:(x,y+2),lambda x,y:(-x-y+1,x),lambda x,y:(-x,-y),lambda x,y:(y,x)):
 p=[ii[tuple(v%(2*L)for v in fn(x,y))]for x,y in xy];assert {tuple(sorted((p[i],p[j])))for i,j,w in g.edges}=={(i,j)for i,j,w in g.edges};maps.append(p)
left=set(D);orbits=[]
while left:
 p=min(left);orb={p};todo=[p]
 while todo:
  w=todo.pop()
  for pmap in maps:
   q=tuple(sorted((pmap[i],t)for i,t in w))
   if q not in orb:orb.add(q);todo.append(q)
 c=sum(D.get(q,0)for q in orb)
 orbits.append((p,len(orb),c))
 left-=orb
print('space group orbits',len(orbits),'nonzero',sum(c!=0 for p,n,c in orbits),'sym cap',F(sum(abs(c)for p,n,c in orbits),den),flush=True)
print('nonzero orbit structure',[(p,n,c)for p,n,c in orbits if c],flush=True)
def tr3(p):
 out=0
 for q in h:
  w,ph=mul(p,q)
  if ph%2==0:out+=h2.get(w,0)*(1 if ph==0 else -1)
 return out
t3=sum(c*tr3(p)for p,n,c in orbits);print('Tr H³ D',F(t3,64*den),flush=True)
def tr4(p):
 out=0
 for q,c in h2.items():
  if not c:continue
  w,ph=mul(p,q)
  if ph%2==0:out+=c*h2.get(w,0)*(1 if ph==0 else -1)
 return out
t4=sum(c*tr4(p)for p,n,c in orbits);print('Tr H⁴ D',F(t4,256*den),flush=True)
# Static equal-time difference (not susceptibility): coefficients from exact unit-modulus phase dot.
Ds={}
for i in range(N):
 for j in range(i+1,N):
  def d(m):return sum(sc*v[i]*v[j]for sc,v in m.components)
  c=(d(G)-d(K))/(2*N)
  if c:Ds[((i,3),(j,3))]=c
print('Sdiff words',len(Ds),'cap',sum(abs(c)for c in Ds.values()),'tr0,1,2',dot(Ds,{}),dot(Ds,h)/4,dot(Ds,h2)/16,flush=True)
left=set(Ds);ors=[]
while left:
 p=min(left);orb={p};todo=[p]
 while todo:
  w=todo.pop()
  for pmap in maps:
   q=tuple(sorted((pmap[i],t)for i,t in w))
   if q not in orb:orb.add(q);todo.append(q)
 c=sum(Ds.get(q,0)for q in orb);ors.append((p,len(orb),c));left-=orb
print('Sdiff orbits',len(ors),'nonzero',sum(c!=0 for p,n,c in ors),'tr3',sum(c*tr3(p)for p,n,c in ors)/64,flush=True)
print('Sdiff tr4',sum(c*tr4(p)for p,n,c in ors)/256,flush=True)
print('D frob2',F(sum(v*v for v in D.values()),den*den),'H tr4',F(sum(v*v for v in h2.values()),256),flush=True)
