"""Exact finite spectral sum-rule and spin-1/2 Pauli-current kernel.
Input scales are squares of real component multipliers. No rescaling implicit.
All energy inputs physical, e.g. spin S=Pauli/2, modes normalized 1/sqrt(N).
"""
from dataclasses import dataclass
from fractions import Fraction as F
from math import lcm,isqrt
from collections import defaultdict,Counter
P=10**12
def lo(x,p=P):x=F(x);return F(x.numerator*p//x.denominator,p)
def hi(x,p=P):return -lo(-F(x),p)
def sqrtlo(x,p=P):x=F(x);assert x>=0;return F(isqrt(x.numerator*p*p//x.denominator),p)
def sqrthi(x,p=P):
 x=F(x);r=sqrtlo(x,p);return r if r*r==x else r+F(1,p)
@dataclass(frozen=True)
class Mode:
 """Hermitian components O_a=sqrt(scale2_a)*sum_i values_i S_i^z/sqrt(N).
 Output sums component autocorrelations; complex cross terms need separately proved symmetry.
 """
 components:tuple
 def __post_init__(self):
  assert self.components and all(F(s)>=0 and all(type(x)==int for x in v) for s,v in self.components)
  n=len(self.components[0][1]);assert n and all(len(v)==n for s,v in self.components)
 @property
 def n(self):return len(self.components[0][1])
@dataclass(frozen=True)
class SpinGraph:
 """Literal unordered unique pair edges (i,j,J), physical spin-half coupling."""
 n:int
 edges:tuple
 def __post_init__(self):
  assert self.n>0 and all(0<=i<j<self.n and F(w)!=0 for i,j,w in self.edges)
  assert len({(i,j)for i,j,w in self.edges})==len(self.edges)
 def incident(self):
  s=[set()for _ in range(self.n)]
  for k,(i,j,w) in enumerate(self.edges):s[i].add(k);s[j].add(k)
  return s
def comm(a,b):
 """[P_a,P_b]=2 i sign P_out, or zero; words sorted (site, Pauli 1,2,3)."""
 x=dict(a);phase=0
 for i,j in b:
  k=x.get(i,0)
  if k==0:x[i]=j
  elif k==j:del x[i]
  else:
   phase+=(1 if (k,j) in ((1,2),(2,3),(3,1)) else 3);x[i]=6-k-j
 if phase%2==0:return None
 return tuple(sorted(x.items())),(1 if phase%4==1 else -1)
def fsum_coeff(graph,mode):
 """If SU2-invariant state: F = sum_b coeff_b <S_i·S_j>. No orbit equality assumed."""
 assert graph.n==mode.n
 return tuple(-F(2,3*graph.n)*F(w)*sum(F(s)*(v[i]-v[j])**2 for s,v in mode.components)for i,j,w in graph.edges)
def moment_cap(graph,mode,return_words=False):
 """Uniform norm upper of sum_a [J_a,[H,J_a]], integer Pauli aggregation.
 D(e,g)=sum scale2*(f_i-f_j)*(f_k-f_l). Common denominator 64*N*wden^3*rden.
 """
 assert graph.n==mode.n
 E=graph.edges;N=graph.n;inc=graph.incident()
 wd=lcm(*(F(w).denominator for i,j,w in E)) if E else 1
 rd=lcm(*(F(s).denominator for s,v in mode.components))
 weights=[int(F(w)*wd)for i,j,w in E];scales=[int(F(s)*rd)for s,v in mode.components]
 d=[[v[i]-v[j]for s,v in mode.components]for i,j,w in E]
 active={k for k,D in enumerate(d)if any(s*a for s,a in zip(scales,D))}
 def neigh(vertices):return set().union(*(inc[v]for v in vertices))
 def c(k):
  i,j,w=E[k];return (((i,2),(j,1)),1),(((i,1),(j,2)),-1)
 def h(k):
  i,j,w=E[k];return tuple(((i,t),(j,t))for t in (1,2,3))
 def dot(k,j):return sum(s*a*b for s,a,b in zip(scales,d[k],d[j]))
 out=defaultdict(int);naive=0;triples=0
 for g in sorted(active):
  gs=set(E[g][:2])
  for b in sorted(neigh(gs)):
   inner=defaultdict(int)
   for p in h(b):
    for q,v in c(g):
     z=comm(p,q)
     if z:inner[z[0]]+=z[1]*v
   for e in sorted(neigh(gs|set(E[b][:2]))&active):
    triples+=1
    d4=dot(e,g)*weights[e]*weights[b]*weights[g]
    naive+=48*abs(d4)
    if not d4:continue
    for p,w in c(e):
     for q,v in inner.items():
      if not v:continue
      z=comm(p,q)
      if z:out[z[0]]-=4*d4*z[1]*w*v
 out={p:a for p,a in out.items()if a}
 den=64*N*wd**3*rd
 cap=F(sum(abs(a)for a in out.values()),den);naive=F(naive,den);assert 0<=cap<=naive
 result={'cap':str(cap),'naive':str(naive),'words':len(out),'groups':sorted(Counter(out.values()).items()),'triples':triples,'den':den,'active_edges':len(active)}
 return (result,out) if return_words else result
def chi_from_S(s,fu,T):
 """Smallest nonnegative root of T²χ²+fuχ/4≥s², outward lower rational grid."""
 s,fu,T=map(F,(s,fu,T));assert s>=0 and fu>=0 and T>0
 a,b=0,int(s/T*P)+1
 while b-a>1:
  c=(a+b)//2;x=F(c,P)
  if T*T*x*x+fu*x/4<=s*s:a=c
  else:b=c
 return F(a,P)
def G_bounds(fl,fu,M,nu2L,nu2U):
 """Nonzero imaginary frequency; bounds on ν² mandatory, not static/contact."""
 fl,fu,M,nu2L,nu2U=map(F,(fl,fu,M,nu2L,nu2U))
 assert 0<=fl<=fu and 0<=M and 0<nu2L<=nu2U and (M>0 or fl==0)
 return (lo(fl*fl/(M+fl*nu2U))if fl else F(0),hi(fu/nu2L)if M>0 else F(0))
@dataclass(frozen=True)
class SpectralInput:
 """Physical units: F energy, M3 energy^3, S dimensionless, chi inverse energy.
 T>0 and fsum nonnegative. F=0 not necessarily chi=0 owing degenerate contact mass.
 """
 T:F
 F_L:F
 F_U:F
 M3_U:F
 S_L:F
 S_U:F
 def __post_init__(self):
  assert self.T>0 and 0<=self.F_L<=self.F_U and self.M3_U>=0 and 0<=self.S_L<=self.S_U
  assert self.M3_U>0 or self.F_L==0
def spectral(x,terms=8):
 T,fl,fu,M,sl,su=map(F,(x.T,x.F_L,x.F_U,x.M3_U,x.S_L,x.S_U));assert terms>=0
 # M3=0 implies all positive-frequency weight zero exactly even if provided F_U loose.
 if M==0:fu=F(0)
 if fl:
  sl=max(sl,sqrtlo(fl**3/(4*M)))
 g=[G_bounds(fl,fu,M,(6*T*j)**2,(F(44,7)*T*j)**2)for j in range(1,terms+1)]
 cl=max(lo(fl*fl/M)if fl else F(0),chi_from_S(sl,fu,T))
 cu=hi(su/T-2*sum(l for l,h in g));assert cl<=cu and sl<=su
 return {'S':[str(lo(sl)),str(hi(su))],'chi':[str(cl),str(cu)],'G_L':[str(l)for l,h in g],'G_U':[str(h)for l,h in g],
 'band_cutoff_sq':str(2*M/fl)if fl else None,'band_weight_L':str(fl/2)}
def dominance(delta,M,T):
 """Positive energy-weighted difference bound; not static or low-frequency ordering."""
 delta,M,T=map(F,(delta,M,T))
 assert M>=0 and T>0
 if delta<=0:return None
 assert M>0
 W2=2*M/delta;z=W2/(36*T*T);j=max(1,isqrt(z.numerator//z.denominator))
 while 36*T*T*j*j<W2:j+=1
 return {'W2':str(W2),'band_and_nu2G_diff_L':str(delta/2),'min_Matsubara_index':j}
def tv_cap(z,zp,w4,V):
 """Spinless tV t=1 regular sign mode, centered density interaction, z' active regular degree.
 Requires exact convolution identity for kinetic and uniform local Δ²/Δ⁴ moments; caller validates.
 Returns tighter outward rational roots than simple 7/2,5/2 prior controls.
 """
 V=F(V);assert z>=zp>0 and w4>=0 and V>=0
 return 8*sqrthi(F(zp*w4))+2*z*V*(3*zp+sqrthi(F(w4)))
