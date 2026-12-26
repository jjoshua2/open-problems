from fractions import Fraction as F
from itertools import product
from math import isqrt
from collections import defaultdict
import json

def add(a,b,s=1):
 c=dict(a)
 for k,v in b.items():c[k]=c.get(k,0)+s*v
 return {k:v for k,v in c.items()if v}
def mul(a,s):return {k:v*s for k,v in a.items()if v*s}
def dot(a,b):return sum(v*b.get(k,0)for k,v in a.items())
def hopvec(v,i,j,amp=-1):
 d=defaultdict(int)
 for x,c in v.items():
  for p,q in ((i,j),(j,i)):
   if (x>>q&1) and not(x>>p&1):
    y=x^(1<<q);s=(-1)**((x&((1<<q)-1)).bit_count()+(y&((1<<p)-1)).bit_count())
    d[y^(1<<p)]+=amp*s*c
 return {k:v for k,v in d.items() if v}
def H(v,edges):
 a={}
 for i,j,s in edges:a=add(a,hopvec(v,i,j,s))
 return a
def seed(n):
 return {sum(1<<(2*i+x)for i,x in enumerate(bits)):1 for bits in product((0,1),repeat=n)}
def charge(x,n):return tuple(((x>>(2*i))&3).bit_count() for i in range(n))
def support(v,n):return {charge(x,n)for x in v}
def frac(x):return str(F(x))
def allmat(v,edges,norm):
 return [[frac(F(dot(a,H(b,edges)),norm))for b in v]for a in v]
def gram(v,norm):return [[frac(F(dot(a,b),norm))for b in v]for a in v]
def sqrtu(x,scale=10**12):return F(isqrt(x.numerator*scale*scale//x.denominator)+1,scale)
def sqrtl(x,scale=10**12):return F(isqrt(x.numerator*scale*scale//x.denominator),scale)
def R(E,A,B,Q,ep):return (E+2*ep*B+ep*ep*Q)/(1+ep*ep*A)
def opt(E,A,B,Q):
 C=Q-E*A;assert A>0
 if not B:return dict(E0=frac(E),A=frac(A),B=frac(B),Q=frac(Q),C=frac(C),epsilon='0 or pure direction',U=frac(min(E,Q/A)),control='zero gradient')
 rad=C*C+4*A*B*B;slo=sqrtl(rad);shi=sqrtu(rad)
 delta_lo=(C-shi)/(2*A);delta_hi=(C-slo)/(2*A)
 eps0=(delta_lo+delta_hi)/(2*B);epsilon=F(round(eps0*10000),10000)
 U=R(E,A,B,Q,epsilon)
 assert E+delta_lo<=U and U<E
 return dict(E0=frac(E),A=frac(A),B=frac(B),Q=frac(Q),C=frac(C),epsilon=frac(epsilon),U=frac(U),spectrum_lower=frac(E+delta_lo),spectrum_upper=frac(E+delta_hi))
def inspect(n,periodic=None):
 psi=seed(n);norm=dot(psi,psi)
 intern=[(2*i,2*i+1,-1)for i in range(n)]
 seam=[(2*i+1,2*i+2,-1)for i in range(n-1)]
 if periodic is not None:seam.append((2*n-1,0,periodic))
 assert len(set(tuple(sorted((i,j)))for i,j,s in intern+seam))==len(intern)+len(seam)
 ks=[hopvec(psi,*z)for z in seam]
 assert all(dot(psi,v)==0 for v in ks)
 for i,v in enumerate(ks):
  for j,w in enumerate(ks):
   assert (not support(v,n)&support(w,n)) == (n>2 and i!=j)
 G=gram(ks,norm);HM=allmat(ks,intern,norm);KM=allmat(ks,seam,norm)
 base=F(dot(psi,H(psi,intern+seam)),norm)
 single=opt(base,F(dot(ks[0],ks[0]),norm),F(dot(psi,H(ks[0],intern+seam)),norm),F(dot(ks[0],H(ks[0],intern+seam)),norm))
 coeff=[F(1,10),F(1,4),F(1,2)]
 vec=psi
 for v in ks:vec=add(vec,v,F(-1,4))
 linear=F(dot(vec,H(vec,intern+seam)),dot(vec,vec))
 out=dict(n=n,periodic=periodic,G=G,H0=HM,seam=KM,single=single,linear=frac(linear))
 if n==4:
  e=[0,2];f=[1,3]
  v=hopvec(ks[e[0]],*seam[e[1]])
  if periodic is not None:
   w=hopvec(ks[f[0]],*seam[f[1]])
   out['double_overlap']=frac(F(dot(v,w),norm))
   out['double_H']=frac(F(dot(v,H(w,intern+seam)),norm))
   out['double_support_intersection']=len(support(v,n)&support(w,n))
   out['linear_double_cross']=allmat(ks+[v,w],intern+seam,norm)
  # matched two-pair product, same eps on chosen seams; outer expectations vanish.
  ep=F(-1,2);trial=add(add(add(psi,ks[e[0]],ep),ks[e[1]],ep),v,ep*ep)
  assert all(sum(c[:2])==2 and sum(c[2:])==2 for c in support(trial,n))
  Eouter=dot(trial,H(trial,[s for j,s in enumerate(seam)if j not in e]))
  assert Eouter==0
  out['matching_U']=frac(F(dot(trial,H(trial,intern+seam)),dot(trial,trial)))
  assert out['matching_U']==str(2*R(F(-2),F(1,2),F(1,2),F(0),ep))
 return out
def spin_raw(v,i,j):
 d=defaultdict(int)
 for x,c in v.items():
  a=(x>>i)&1;b=(x>>j)&1
  d[x]+=c*(1 if a==b else -1)
  if a!=b:d[x^(1<<i)^(1<<j)]+=2*c
 return {k:v for k,v in d.items()if v}
def spin_z(v,i,j):return {x:c*(1 if (x>>i&1)==(x>>j&1) else -1)for x,c in v.items()}
def spin_toy():
 # Same exact bit representation as number of down spins, distinct from fermionic CAR.
 s={6:1,10:-1,5:-1,9:1} # |singlet(01)> singlet(23)> = (10-01)⊗(10-01)
 # Each of 01 and23 has exactly1 down spin. Check normalized singlet:
 assert spin_raw(s,0,1)==mul(s,-3) and spin_raw(s,2,3)==mul(s,-3)
 v=spin_raw(s,1,2);z=spin_z(s,1,2);w=add(v,z,-1);n=dot(s,s)
 assert dot(s,v)==0 and dot(z,w)==0 and charge(6,2)==(1,1)
 neutral=support(z,2);charged=support(w,2)
 assert neutral=={(1,1)} and (1,1)not in charged
 a=F(dot(z,z),n);b=F(dot(w,w),n);assert (a,b)==(1,2)
 h=add(add(spin_raw(v,0,1),spin_raw(v,2,3)),spin_raw(v,1,2))
 # Polarized seed cannot gain via centered seam. Outer magnetization gives nonzero seam energy.
 z0={0:1};w0=spin_raw(z0,0,1);assert w0==z0
 # Anti-aligned fixed local magnetization, neutral expectation nonzero; centering yields flip.
 u={1:1};v=spin_raw(u,0,1);m=dot(u,v);vv=add(v,u,-m);A=dot(vv,vv);B=dot(u,spin_raw(vv,0,1));Q=dot(vv,spin_raw(vv,0,1))
 assert (m,A,B,Q)==(-1,4,4,-4)
 rr=F(m-2*F(1,2)*B+F(1,4)*Q,1+F(1,4)*A);assert rr==-3
 return dict(raw_spin_convention='4*SdotS',singlet_pair_neutral_norm=str(a),singlet_pair_charged_norm=str(b),polarized_centered_norm='0',polarized_outer_seam='1',anti_aligned_E0=str(m),anti_aligned_A=str(A),anti_aligned_B=str(B),anti_aligned_Q=str(Q),anti_aligned_centered_eps='-1/2',anti_aligned_exact_U=str(rr))

rows=[inspect(2),inspect(2,-1),inspect(2,1),inspect(3),inspect(3,-1),inspect(3,1),inspect(4),inspect(4,-1),inspect(4,1)]
from pathlib import Path
assert dict(fermion=rows,spin=spin_toy())==json.loads(Path('toy_results.json').read_text())
print('all heldout CAR/neutral spin/overlap/triangle/closure controls PASS')
