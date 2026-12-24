"""Independent exact rational finite geometry, reciprocal multiplicity and CAR norm audit."""
import json,gzip,itertools,math,bisect
from fractions import Fraction as Q
from collections import Counter
from math import isqrt
from pathlib import Path
import sys
N=int(sys.argv[1]);Nup=int(sys.argv[2]);Ndn=N-Nup;stretch=Q(sys.argv[3]);Sspin=1 if Ndn==0 else 2;assert Ndn==0 or Nup==Ndn
D=json.load(gzip.open('old_witness_rational.json.gz','rt'))
meta=json.load(open('metadata.json'));prior=json.load(open('prior.json'))
targets=[x for x in meta['instances'] if x['n_sites']==N and x['params']['N_up']==Nup and x['params']['N_dn']==Ndn and x['lattice']=='triangular']
assert len(targets) in (1,2) and all(x['model']=='HEG2D' and x['boundary']=='P' and x['params']['twist']=='Gamma' for x in targets)
class I:
 def __init__(self,l,h=None):self.l=Q(l);self.h=Q(l if h is None else h);assert self.l<=self.h
 def __add__(self,b):b=cast(b);return I(self.l+b.l,self.h+b.h)
 __radd__=__add__
 def __neg__(self):return I(-self.h,-self.l)
 def __sub__(self,b):return self+(-cast(b))
 def __rsub__(self,b):return cast(b)-self
 def __mul__(self,b):
  b=cast(b);v=[self.l*b.l,self.l*b.h,self.h*b.l,self.h*b.h];return I(min(v),max(v))
 __rmul__=__mul__
 def __truediv__(self,b):
  b=cast(b);assert b.l>0;return self*I(1/b.h,1/b.l)
 def __rtruediv__(self,b):return cast(b)/self
 def square(self):return I(0 if self.l<=0<=self.h else min(self.l*self.l,self.h*self.h),max(self.l*self.l,self.h*self.h))
def cast(x):return x if isinstance(x,I) else I(x)
DEN=10**30
def root2(v):
 v=cast(v);assert v.l>=0
 def low(x):return Q(isqrt(x.numerator*DEN*DEN//x.denominator),DEN)
 return I(low(v.l),low(v.h)+Q(1,DEN))
def root3(v):
 v=cast(v);assert v.l>0
 def low(x):
  x=x*DEN**3;l=0;u=2**((x.numerator.bit_length()-x.denominator.bit_length()+5)//3+2)
  while u-l>1:
   m=(l+u)//2
   if m**3<=x:l=m
   else:u=m
  return Q(l,DEN)
 return I(low(v.l),low(v.h)+Q(1,DEN))
def atan(q,m):
 s=sum((-1)**j*Q(1,q**(2*j+1)*(2*j+1)) for j in range(m));t=s+(-1)**m*Q(1,q**(2*m+1)*(2*m+1));return min(s,t),max(s,t)
a,b=atan(5,40);c,d=atan(239,16)
pl,ph=16*a-4*d,16*b-4*c
PI=I(Q('3.14159265358979323846264338327950288'),Q('3.14159265358979323846264338327950289'))
assert PI.l<pl<=ph<PI.h
L=root2(PI*N);dk=root2(8*PI/(N*root2(Q(3))));vol=L*L
sh=[Q(D['unit'])*x*stretch for x in D['shells']];T=sh[-1]
M=1
while (dk*root2(Q(3,4))).l*(M+1)<=T:M+=1
# Independent support enumeration: integer squared radius then exact reciprocal interval discrimination.
zmax=3*M*M
inside={}
for z in range(zmax+1):
 if z==0:rr=I(0)
 else:rr=dk*root2(Q(z))
 if rr.l>T:continue
 assert rr.h<T or z==0,('boundary ambiguous',z)
 c=bisect.bisect_right(sh,rr.l)-1
 assert c>=0 and c<len(sh)-1 and (rr.l>sh[c] or z==0) and rr.h<sh[c+1]
 inside[z]=(rr,c)
# Independent transfer q cell classification over the entire possible squared-radius range.
qc=[Q(D['unit'])*x*stretch for x in D['qcells']];activeq=0
for z in range(1,12*M*M+1):
 r=dk*root2(Q(z))
 if r.l>qc[-1]:continue
 assert r.h<qc[-1]
 j=bisect.bisect_right(qc,r.l)-1
 assert j>=0 and j<len(qc)-1 and r.l>qc[j] and r.h<qc[j+1]
 if D['beta_int'][j]>0:activeq+=1
# Two exact independent counts: cubic integer enumeration vs signed-permutation orbit multiplicities.
metric=lambda a,b:a*a+b*b-a*b
pts={(a,b) for a,b in itertools.product(range(-M,M+1),repeat=2) if metric(a,b) in inside}
counts=Counter(metric(a,b) for a,b in pts)
def orbit(a,b):
 base={(a,b),(b,a),(a,a-b),(a-b,a),(b,b-a),(b-a,b)}
 return base|{(-x,-y) for x,y in base}
leftpts=set(pts);orbc=Counter();orbits=0
while leftpts:
 a,b=min(leftpts);o=orbit(a,b);assert o<=pts and o<=leftpts and all(metric(x,y)==metric(a,b) for x,y in o)
 orbc[metric(a,b)]+=len(o);orbits+=1;leftpts-=o
assert counts==orbc

# Lowest 123 reciprocal integer norms per spin, using actual counts and a proven cutoff.
zsum=0;left=Nup
for z,c in sorted(counts.items()):
 k=min(c,left);zsum+=z*k;left-=k
 if left==0:break
assert left==0 and (dk*root2(Q(3,4))).l*(M+1)>T
kin=dk.square()*zsum*Sspin/(2*N)
# Independently exact rational paired f/e row normalization with actual 2D grid.
rows=[json.loads(l) for l in open('replay.log') if l.startswith('{')]
diag=[x for x in rows if x.get('diagnostics') and Q(x['stretch'])==stretch and x['N']==N and x['Nup']==Nup]
assert diag and all(x['grid']==sum(counts.values()) and x['orbits']==orbits and x['radius_shells']==len(counts) for x in diag)
F=D['F'];den=D['scale_den'];threshold=D['thresholds'];pairs=D['pairs']
assert len(F[0])==len(F[3])==len(threshold)
A=[I(0) for row in threshold];B=[I(0) for row in threshold];C=[I(0) for pair in pairs]
for z,m in counts.items():
 r,j=inside[z];u=(r-sh[j])/(sh[j+1]-sh[j]);fs=[];es=[]
 for a,t in enumerate(threshold):
  f=Q(F[0][a][j],den)+u*Q(F[0][a][j+1]-F[0][a][j],den) if j<t else I(0)
  e=Q(F[3][a][j],den)+u*Q(F[3][a][j+1]-F[3][a][j],den) if j>=t else I(0)
  assert f.l>=0 and e.l>=0
  fs.append(f);es.append(e);A[a]+=m*f.square();B[a]+=m*e.square()
 for p,(i,j) in enumerate(pairs):C[p]+=m*fs[i]*es[j]
total=sum(A,I(0))+sum(B,I(0));save=I(0)
for p,(i,j) in enumerate(pairs):
 if (A[i]+B[j]).l>0:save+=C[p].square()/(A[i]+B[j])
norm=Sspin*(total-save)/vol
aud=[]
for scale in sorted({Q(x['scale']) for x in diag}):
 v=norm*scale**2;assert v.h<1
 for x in diag:
  if Q(x['scale'])==scale:assert v.h<=Q.from_float(x['row_norm_upper'])
 aud.append({'scale':str(scale),'norm_upper':float(v.h),'norm_lower':float(v.l)})
out={'N':N,'Nup':Nup,'Ndn':Ndn,'stretch':str(stretch),'grid':sum(counts.values()),'orbits':orbits,'radius_shells':len(counts),'active_q_radius_count':activeq,'kinetic_integer_sum_each_spin':zsum,'kinetic_Ha_per_e_lower':float(kin.l),'kinetic_Ha_per_e_upper':float(kin.h),'scale_audits':aud,'official_metadata_blobs':{x['instance_id']:x['sha'] for x in targets}}
print(json.dumps(out,indent=2))
Path(f'audit_norm_geometry_{N}_{Nup}_{stretch.numerator}_{stretch.denominator}.json').write_text(json.dumps(out,indent=2)+'\n')
