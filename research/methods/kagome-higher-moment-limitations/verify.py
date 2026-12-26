from spectral_kernel import *
from prior_geometry import kagome,root3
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

# Actual 36 elementary chordless hexagons, exact colors. No short winding (< full 6-cell period).
Aadj=[set()for _ in pts]
for i,j,w in g.edges:Aadj[i].add(j);Aadj[j].add(i)
cycles=set()
def walk(p):
 if len(p)==6:
  if p[0] in Aadj[p[-1]] and all(q not in Aadj[r]for i,r in enumerate(p)for j,q in enumerate(p)if i<j and j-i not in (1,5)):
   cycles.add(min(tuple(p),tuple([p[0]]+list(reversed(p[1:])))))
  return
 for i in Aadj[p[-1]]:
  if i>p[0] and i not in p:walk(p+[i])
for i in range(N):walk([i])
assert len(cycles)==36
for p in cycles:
 gs=[(0,2,1)[pts[i][2]]for i in p];ks=[(pts[i][0]-pts[i][1]+(0,2,1)[pts[i][2]])%3 for i in p]
 assert len(set(gs[:3]))==3 and gs[:3]==gs[3:] and ks[0]!=ks[1] and ks[::2]==[ks[0]]*3 and ks[1::2]==[ks[1]]*3
assert D.get((),0)==dot(D,h)==dot(D,h2)==t3==0 and F(t4,256*den)==F(9,16)
assert dot(Ds,h)==dot(Ds,h2)==sum(c*tr3(p)for p,n,c in ors)==sum(c*tr4(p)for p,n,c in ors)==0
D2=F(sum(v*v for v in D.values()),den*den);H4=F(sum(v*v for v in h2.values()),256)
assert D2==F(89,768) and H4==F(77355,16) and D2*H4<24**2
B=F(162);C=2*24*B**3/120;beta0=F(1,200000000)
assert B*beta0<=F(1,2) and C*beta0<F(3,256)
# all beta in (0,beta0] => D_beta>=3 beta^4/512. M5_Gamma≤(2B)^2 M3_Gamma.
Dlo=F(3,512)*beta0**4;M5=(2*B)**2*F(a['cap']);nu2=2*M5/Dlo
x=nu2*beta0**2/36
from math import isqrt
l=isqrt(x.numerator//x.denominator)
while 36*l*l<nu2*beta0**2:l+=1
print('beta0',str(beta0),'D_lower_at_beta0',str(Dlo),'nu2_threshold',str(nu2),'Matsubara_index_at_beta0',l,flush=True)
import json
json.dump({'actual_N':N,'D_words':len(D),'D_norm':str(F(sum(abs(x)for x in D.values()),den)),'D_trace_coefficients':['0','0','0','0','9/16'],'D_space_orbits':[[[list(z)for z in p],n,c]for p,n,c in orbits],'Sdiff_trace_coefficients':['0']*5,'Sdiff_words':len(Ds),'Sdiff_orbits':[[[list(z)for z in p],n,str(c)]for p,n,c in ors],'D2':str(D2),'H4':str(H4),'B':str(B),'remainder_coefficient':str(C),'beta0':str(beta0),'D_lower_coeff':'3/512','M5_Gamma_U':str(M5),'nu2_at_beta0':str(nu2),'index_at_beta0':l,'elementary_hexagons':len(cycles)},open('actual_results.json','w'),indent=2)
