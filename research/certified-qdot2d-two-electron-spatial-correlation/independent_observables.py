from fractions import Fraction as F
from math import factorial,isqrt
import json,sys,base64,hashlib,tarfile,io
def floor(x,n): return F((x*n).numerator//(x*n).denominator,n)
def sq(x): 
 n=10**120;t=isqrt((x*n*n).numerator//(x*n*n).denominator);return F(t,n),F(t+1,n)
def pairmul(a,b):
 p=[x*y for x in a for y in b];return min(p),max(p)
def sumv(v):
 v=list(v);return tuple(sum(x[i] for x in v) for i in range(2))
def scl(a,c):return pairmul(a,(c,c))
def ratio(a,b):
 assert b[0]>0, b
 return pairmul(a,(F(1)/b[1],F(1)/b[0]))
def arctan(q):
 s=sum(F((-1)**k,(2*k+1)*q**(2*k+1)) for k in range(130));return s,s+F(1,261*q**261)
p,q=arctan(5),arctan(239);pi=(16*p[0]-4*q[1],16*p[1]-4*q[0])
def full(C,g):
 def m(n):
  if n%2==0:return (F(factorial(n//2),2*g**(n//2+1)),)*2
  j=(n+1)//2;c=F(factorial(2*j),2*4**j*factorial(j)*g**j)
  return scl((sq(pi[0]/g)[0],sq(pi[1]/g)[1]),c)
 return sumv(scl(m(n),c) for n,c in enumerate(C))
def partial(C,g,z):
 # Instead of recurrence, integrate polynomial square times the exponential Taylor polynomial.
 # Factor x=u t, each moment u^(n+2) sum_k (-z)^k/(k!(n+2+2k)).
 # Bound even/odd pointwise e^-zt², multiplying by P(ut)^2 >=0, so integrated difference sign preserved.
 y=z/g; u=sq(y); D=[scl((1,1) if n%2==0 else u,c*y**(n//2+1)) for n,c in enumerate(C)]
 terms=[F(1)]
 for k in range(1,401):terms.append(-terms[-1]*z/k)
 M=[]
 for n in range(len(C)):
  hi=sum(t/F(n+2+2*k) for k,t in enumerate(terms));lo=hi-terms[-1]*z/F(401*(n+804))
  M.append(pairmul(D[n],(lo,hi)))
 return sumv(M)
def verify(A,R):
 for c,r in zip(A['rows'],R):
  P=list(map(F,c['coefficients'])); P=[p/max(map(abs,P)) for p in P];C=[sum(P[i]*P[n-i] for i in range(max(0,n-len(P)+1),min(len(P)-1,n)+1)) for n in range(2*len(P)-1)]
  w=F(c['omega']);g=w*c['a']**2/2;S=full(C,g)
  d=sq((F(c['U'])-F(c['L']))/(F(c['E1'])-F(c['L'])+w))[1]
  def check(I,old):
   a,b=map(F,old);assert a<=max(0,I[0]-d)<=min(1,I[1]+d)<=b
  t=ratio(full(C,2*g),S);check((1-t[1],1-t[0]),r['obtuse'])
  for mode in ['pair_r_le_bohr','pair_r_sqrtomega_le']:
   for k,v in r[mode].items():
    z=F(k)**2/2*(w if mode=='pair_r_le_bohr' else 1);check(ratio(partial(C,g,z),S),v)
  print(c['id'],'11 independent exact interval checks PASS',flush=True)

if __name__=='__main__':
 from pathlib import Path
 verify(json.loads(Path(sys.argv[1]).read_text()),json.loads(Path(sys.argv[2]).read_text()))
