"""Independent exact rational finite geometry, reciprocal multiplicity and CAR norm audit."""
import json,gzip,itertools,math,bisect
from fractions import Fraction as Q
from collections import Counter
from math import isqrt
from pathlib import Path
import sys
N=int(sys.argv[1]);stretch=Q(sys.argv[2]);shape=sys.argv[3];Nup=int(sys.argv[4]);Ndn=N-Nup;S=1 if Ndn==0 else 2
assert shape in ("fcc","bcc")
D=json.load(gzip.open('witness_rational.json.gz','rt'))
meta=json.load(open('metadata.json'));prior=json.load(open('prior.json'))
targets=[x for x in meta['instances'] if x['n_sites']==N and x['params']['N_up']==Nup and x['params']['N_dn']==Ndn and x['lattice']==shape]
assert targets and all(x['model']=='HEG3D' and x['lattice']==shape and x['boundary']=='P' and x['params']['twist']=='Gamma' for x in targets)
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
mult=4 if shape=="fcc" else 2
L=root3(4*PI*N*mult/3);dk=2*PI/L;vol=L*L*L/mult
sh=[Q(D['unit'])*x*stretch for x in D['shells']];T=sh[-1]
M=1
while dk.l*(M+1)<=T:M+=1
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
# Independently verify A B = I and integer primitive coordinate inversion.
A=[[Q((0 if i==j else 1) if shape=="fcc" else (-1 if i==j else 1),2) for j in range(3)] for i in range(3)]
B=[[(-1 if i==j else 1) if shape=="fcc" else (0 if i==j else 1) for j in range(3)] for i in range(3)]
assert all(sum(A[i][k]*B[k][j] for k in range(3))==(i==j) for i in range(3) for j in range(3))
def allowed(x,y,z):return (x%2==y%2==z%2) if shape=="fcc" else (x+y+z)%2==0
AA=[[int(2*v) for v in row] for row in A]
counts=Counter();
for x,y,z in itertools.product(range(-M,M+1),repeat=3):
 s=x*x+y*y+z*z
 if s not in inside:continue
 k=(x,y,z); h2=[sum(AA[i][j]*k[j] for j in range(3)) for i in range(3)]
 ok=all(v%2==0 for v in h2);assert ok==allowed(x,y,z)
 if ok:
  assert tuple(sum(B[i][j]*h2[j] for j in range(3)) for i in range(3))==tuple(2*t for t in k)
  counts[s]+=1
orbc=Counter();orbits=0
for x,y,z in itertools.combinations_with_replacement(range(M+1),3):
 s=x*x+y*y+z*z
 if s not in inside or not allowed(x,y,z):continue
 multp=math.factorial(3)
 for c in Counter((x,y,z)).values():multp//=math.factorial(c)
 multp*=2**sum(t>0 for t in (x,y,z))
 orbc[s]+=multp;orbits+=1
assert counts==orbc
zsum=0; sector_zsums=[]
for sector in (Nup,Ndn):
 left=sector; sector_zsum=0
 for z,c in sorted(counts.items()):
  k=min(c,left);zsum+=z*k;sector_zsum+=z*k;left-=k
  if left==0:break
 assert left==0
 sector_zsums.append(sector_zsum)
assert zsum==sum(sector_zsums)
assert dk.l*(M+1)>T
kin=dk.square()*zsum/(2*N)
base={}
for row in targets:
 rs=Q(str(row['params']['rs'])); v=kin/(rs*rs)-Q(9,10)/rs
 lower=Q((v.l*10**9).__floor__(),10**9)
 base[row['instance_id']]={'lower_rational':str(lower),'upper_diagnostic':float(v.h)}
# Selected exact mode scales (all source split candidates share same raw mode grid).
rows=[json.loads(l) for l in open('replay.log') if l.startswith('{')]
diag=[x for x in rows if x.get('diagnostics') and x['N']==N and x['Nup']==Nup and x['shape']==shape and Q(x['stretch'])==stretch]
assert diag and all(x['grid']==sum(counts.values()) and x['orbits']==orbits and x['radius_shells']==len(counts) for x in diag)
F=D['F'][0];den=D['scale_den'];scale_audits=[]
for sc in sorted({tuple(d['scales']) for d in diag}):
 scales=[Q(x) for x in sc];upper=[];lower=[]
 for i in range(3):
  acc=I(0)
  for z,m in counts.items():
   r,j=inside[z];u=(r-sh[j])/(sh[j+1]-sh[j])
   for row in F[i]:
    value=Q(row[j],den)+u*Q(row[j+1]-row[j],den)
    acc+=m*(value*scales[i]).square()
  v=S*acc/vol;assert v.h<1
  upper.append(float(v.h));lower.append(float(v.l))
  for d in diag:
   if tuple(d['scales'])==sc:assert v.h<=Q.from_float(d['mode_norm_uppers'][i])
 scale_audits.append({'scales':list(sc),'mode_norm_lower':lower,'mode_norm_upper':upper})
out={'N':N,'Nup':Nup,'Ndn':Ndn,'shape':shape,'stretch':str(stretch),'grid':sum(counts.values()),'orbits':orbits,'radius_shells':len(counts),'reciprocal_cube_M':M,'active_q_radius_count':activeq,'kinetic_integer_sum_all_spins':zsum,'kinetic_integer_sum_by_spin':sector_zsums,'spin_channels':S,'elementary_baseline':base,'kinetic_Ha_per_e_lower':float(kin.l),'kinetic_Ha_per_e_upper':float(kin.h),'scale_audits':scale_audits,'official_metadata_blobs':{x['instance_id']:x['sha'] for x in targets}}
print(json.dumps(out,indent=2))
Path(f'audit_norm_geometry_{shape}_{N}_{Nup}_{stretch.numerator}_{stretch.denominator}.json').write_text(json.dumps(out,indent=2)+'\n')
