# Independent checker. Does not import certify or screening code.
import json
from fractions import Fraction as Q
D=10**15
def rootdown(x,k):
 assert x>=0
 lo=0;hi=1
 while Q(hi,D)**k<=x:hi*=2
 while hi-lo>1:
  m=(lo+hi)//2
  if Q(m,D)**k<=x:lo=m
  else:hi=m
 assert Q(lo,D)**k<=x<Q(hi,D)**k
 return Q(lo,D)
def atan_interval(t):
 # Positive integral series based on 1/(1+t²u²) and a=t²/(1+t²).
 a=t*t/(1+t*t); factor=t/(1+t*t); term=Q(1);s=term
 for j in range(1,120):
  term*=a*Q(2*j,2*j+1);s+=term
 return factor*s,factor*(s+a**120/(1-a))
def ell_values(t):
 if not t:
  return Q(2),Q(2),Q(2,3),Q(2,3),Q(2,3),Q(2,3)
 c=(1-t*t)/(1+t*t);e=2*t/(1+t*t)
 a,b=atan_interval(t)
 l,h=4*a/e,4*b/e
 xl,xh=(l/2-c)/(e*e),(h/2-c)/(e*e)
 zl,zh=(2/c-h)/(e*e),(2/c-l)/(e*e)
 assert xl>0 and zl>0 and 2*xl+c*c*zl<=h and 2*xh+c*c*zh>=l
 return l,h,xl,xh,zl,zh
def ell_prove(n,w,e,m):
 q,t,R,s=map(Q,[m['q'],m['t'],m['R'],m['s']])
 assert 0<q<1 and 0<=t<1 and R>0 and s>0
 l,h,xl,xh,zl,zh=ell_values(t)
 assert Q(m['J0_low'])<=l and Q(m['X_high'])>=xh and Q(m['Z_high'])>=zh
 # Verify using independently evaluated bounds (not rounded auxiliary diagnostics).
 assert q*w*w/2>=Q(3*n,4)*xh/R**3
 # Positive Coulomb form: cross-interaction minus background self.
 # Directly compute average quadratic inside ellipsoid; self <= 3N²/10 * J0h/R.
 # Algebraic simplification is exact because 2 A² Ixy+C² Iz=I0.
 floor=Q(9*n*n,20)*l/R-Q(3*n*n,20)*(2*xh+zh)*s*s/R**3-Q(3*n,5)/s
 return w+(e-1)*w*rootdown(1-q,2)+floor
def pauli(n):
 # Enumerate every 2D level (n_x+n_y+1), independent of shell arithmetic.
 levels=sorted(i+j+1 for i in range(n+1) for j in range(n+1))
 return sum(levels[:n])
rows=[json.loads(x) for x in open('metadata.jsonl')];results=json.load(open('certified.json'))
assert len(rows)==len(results)==80
for raw,r in zip(rows,results):
 assert r['id']==raw['id'] and r['sha']==raw['sha'] and r['n']==raw['n_sites']
 n,u,d=r['n'],r['up'],r['dn'];w=Q(r['w']);assert u==raw['params']['N_up'] and d==raw['params']['N_dn'] and n==u+d
 assert 0<w<=Q(str(raw['params']['omega']))
 e=pauli(u)+pauli(d);assert e==r['shell_sum']
 S=sum(1 for i in range(n) for j in range(i) if (i<u)==(j<u));O=n*(n-1)//2-S
 q=Q(r['qclassical']);assert 0<q<1
 C=w+(e-1)*w*rootdown(1-q,2)+Q(3*n*(n-1),4)*rootdown(q*w*w/n,3)
 B=ell_prove(n,w,e,r['sphere']);E=ell_prove(n,w,e,r['ellipsoid'])
 p=r['pair'];k,v,a,b0,b1=map(Q,[p['k'],p['v'],p['a'],p['b0'],p['b1']])
 assert 0<=k<1 and 0<=v<1 and a>=0
 K=2*(1-k)/n;V=w*w*(1-v)/(2*n)
 assert V-K*a*a>=0
 # Local energy ground state transform: radial quadratic, slope, 1/r and constant.
 def pair(m,b):
  slope=2*K*a*b;inv=1-K*b*(2*m+1);assert slope>=0 and inv>=0
  C=K*(2*a*(m+1)-b*b)
  R=2*rootdown(slope*inv,2)
  assert R*R<=4*slope*inv
  return C+R
 P=w+(e-1)*w*rootdown(k*v,2)+O*pair(0,b0)+S*pair(1,b1)
 cand={'free':e*w,'classical':C,'sphere':B,'ellipsoid':E,'pair':P}
 for name,b in cand.items():assert b>=Q(r['endpoints'][name]),(r['id'],name)
 assert cand[r['best_key']]>=Q(r['lower']) and Q(r['lower'])==max(Q(v) for v in r['endpoints'].values())//Q(1,10**6)*Q(1,10**6)
 assert Q(r['lower'])<Q(str(r['listed_min']))+Q(1,10**5)
print('PASS all 80 metadata, spin sectors, Pauli shell sums, 160 auxiliary Coulomb witnesses, 160 radial local-energy proofs, all exact endpoint claims')
