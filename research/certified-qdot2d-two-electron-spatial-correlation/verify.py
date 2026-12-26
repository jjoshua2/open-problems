from fractions import Fraction as F
from math import factorial,isqrt
import json,sys,hashlib
from pathlib import Path
N=10**100
def iv(x,y=None):return (F(x),F(x if y is None else y))
def fl(x,n=N):return F((x*n).numerator//(x*n).denominator,n)
def ce(x,n=N):return -fl(-x,n)
def trim(x):return fl(x[0]),ce(x[1])
def add(a,b):return (a[0]+b[0],a[1]+b[1])
def sub(a,b):return (a[0]-b[1],a[1]-b[0])
def mul(a,b):
 z=[x*y for x in a for y in b];return min(z),max(z)
def scale(a,c):return mul(a,iv(c))
def div(a,b):
 assert b[0]>0
 return mul(a,(1/b[1],1/b[0]))
def root(x):
 assert x>=0
 t=isqrt((x*N*N).numerator//(x*N*N).denominator)
 return F(t,N),F(t+1,N)
def atan(q):
 s=sum(F((-1)**k,(2*k+1)*q**(2*k+1))for k in range(100))
 return s,s+F(1,201*q**201)
pi=sub(scale(atan(5),16),scale(atan(239),4))
def sqrt_interval(a):return root(a[0])[0],root(a[1])[1]
def coefs(P):
 C=[F(0)]*(2*len(P)-1)
 for i,x in enumerate(P):
  for j,y in enumerate(P):C[i+j]+=x*y
 return C
def full(C,gamma):
 # M_n=∫x^(n+1) e^-gamma x²
 rt=sqrt_interval(scale(pi,1/gamma))
 m=[iv(1/(2*gamma)),scale(rt,1/(4*gamma))]
 for n in range(2,len(C)):m.append(scale(m[-2],F(n,2)/gamma))
 return sumiv(scale(x,y) for x,y in zip(m,C))
def sumiv(seq):
 t=iv(0)
 for x in seq:t=add(t,x)
 return t
def series(z,j):
 # integral series ∑(-z)^k/(k! (j+2k)); j=0 uses exponential rather than denominator
 term=F(1);S=F(0)
 for k in range(301):
  S+=term/(j+2*k) if j else term
  term*=-z/(k+1)
 # even order 300 upper, next odd lower by integrated Taylor remainder.
 nxt=term/(j+602) if j else term
 assert nxt<=0
 return trim((S+nxt,S))
def incomplete(C,gamma,z):
 y=z/gamma;u=root(y);ex=series(z,0)
 m=[scale(sub(iv(1),ex),1/(2*gamma)),mul(scale(u,y),series(z,3))]
 # record exact positive recurrence before signed coefficient contraction
 for n in range(2,len(C)):
  power=iv(y**(n//2)) if n%2==0 else scale(u,y**(n//2))
  m.append(trim(scale(sub(scale(m[-2],n),mul(power,ex)),1/(2*gamma))))
 return sumiv(scale(x,y)for x,y in zip(m,C))
def prob(I,delta):
 return max(F(0),I[0]-delta),min(F(1),I[1]+delta)
def out(a,n=15):return [str(fl(a[0],10**n)),str(ce(a[1],10**n))]
def work(A):
 rows=[]
 for c in A['rows']:
  w=F(c['omega']);a=F(c['a']);g=w*a*a/2;P=list(map(F,c['coefficients']));assert P[1]==a*P[0] and c['frequency_exact']==c['omega']
  norm=max(abs(x)for x in P);P=[x/norm for x in P];C=coefs(P);S=full(C,g);assert S[0]>0
  E0=F(c['L'])-w;EU=F(c['U'])-w;B=F(c['E1'])
  assert B>EU>=E0
  delta=root((EU-E0)/(B-E0))[1]
  ang=prob(sub(iv(1),div(full(C,2*g),S)),delta)
  ri={}
  for r in map(F,['1','2','3','5','10','20']):
   z=w*r*r/2; val=prob(div(incomplete(C,g,z),S),delta)
   assert val[0]<=val[1];ri[str(r)]=out(val)
  sc={}
  for s in map(F,['1','2','3','4']):
   z=s*s/2;val=prob(div(incomplete(C,g,z),S),delta)
   assert val[0]<=val[1];sc[str(s)]=out(val)
  rows.append({'id':c['id'],'omega':str(w),'relative_trace_distance_upper':str(ce(delta,10**25)),'obtuse':out(ang),'pair_r_le_bohr':ri,'pair_r_sqrtomega_le':sc})
 return rows
if __name__=='__main__':
 A=json.loads(Path(sys.argv[1]).read_bytes())
 for c in A['rows']:
  b=Path('official_'+c['source']+'.json').read_bytes();assert hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()==c['source_sha']
  f=json.loads(b,parse_float=F);p=f['params'];assert f['model']=='QDot2D' and f['lattice']=='harmonic' and f['boundary']=='O' and f['n_sites']==2 and f['instance_id']==c['id'] and p['N_up']==p['N_dn']==1 and p['omega']==F(c['omega'])
 R=work(A)
 # Independent no-Coulomb relative Gaussian and same dimensionless radial scale controls.
 for c in R:
  assert F(c['obtuse'][0])>F(1,2)
  for s,v in c['pair_r_sqrtomega_le'].items():
   z=F(s)**2/2; free=sub(iv(1),series(z,0));assert F(v[1])<free[0]
   # Constant radial polynomial exact intrinsic Gaussian CDF.
   g=F(3,7); c0=div(incomplete([F(1)],g,z),full([F(1)],g));assert c0[0]<=free[1] and c0[1]>=free[0]
 for a,b in zip(R,R[1:]):
  assert F(a['obtuse'][0])>F(b['obtuse'][1])
  for mode in ['pair_r_le_bohr','pair_r_sqrtomega_le']:
   assert all(F(a[mode][k][1])<F(b[mode][k][0]) for k in a[mode])
 print(json.dumps(R,indent=2,sort_keys=True))
