"""Exact interval arithmetic for finite transverse-field Ising chains (Pauli totals)."""
from fractions import Fraction as F
from math import isqrt,factorial
from functools import lru_cache
import json,csv
Q=1<<48
R=1<<44

def sqrt_interval(x,y):
 assert 0<=x<=y
 lo=isqrt(x.numerator*Q*Q//x.denominator)
 hi=isqrt(y.numerator*Q*Q//y.denominator)+1
 assert F(lo,Q)**2<=x and F(hi,Q)**2>y
 return F(lo,Q),F(hi,Q)

def atan_interval(n,terms=64):
 s=sum((F((-1)**k,(2*k+1)*n**(2*k+1)) for k in range(terms)),F(0));t=F((-1)**terms,(2*terms+1)*n**(2*terms+1));return min(s,s+t),max(s,s+t)
@lru_cache(None)
def pi_interval():
 a,b=atan_interval(5);c,d=atan_interval(239);lo,hi=16*a-4*d,16*b-4*c;S=1<<80;u=F((lo*S)//1,S);v=F((hi*S)//1+1,S);assert u<=lo<=hi<=v;return u,v

def cos_series(x,n=36):
 assert 0<=x<=4
 s=sum(((-1)**k*x**(2*k)/factorial(2*k) for k in range(n)),F(0));next=(-1)**n*x**(2*n)/factorial(2*n)
 assert x*x < (2*n+1)*(2*n+2)
 return min(s,s+next),max(s,s+next)
@lru_cache(None)
def cosine_rational_pi(r):
 assert 0<=r<=1;a,b=pi_interval();ll,lh=cos_series(r*b);hl,hh=cos_series(r*a)
 # cos is decreasing on [0,pi]. For endpoint x_hi > pi when r=1, use exact endpoint.
 if r==1:return F(-1),F(-1)
 if r==0:return F(1),F(1)
 assert r*b<a
 return ll,hh

def periodic(n,h):
 assert n>=4 and h>0
 # Perron-Frobenius ground is even under all-spin flip. The equivalent JW
 # Hamiltonian in this parity sector has anti-periodic Majoranas. Singular
 # modes sqrt(h^2+1-2h cos((2k+1)pi/n)); vacuum remains even by continuity
 # from h->infty, since determinant h^n+1 never zero (n even here).
 assert n%2==0
 lo=hi=F(0)
 for k in range(n):
  r=F(2*k+1,n);r=min(r,2-r);a,b=cosine_rational_pi(r)
  l,u=sqrt_interval(max(F(0),h*h+1-2*h*b),h*h+1-2*h*a);lo+=l;hi+=u
 return -hi,-lo

def sturm_count(diag,off,x):
 # Characteristic recurrence of integer tridiagonal evaluated at x/R.
 # Ignore exact zero entries in sign count: counts eigenvalues strictly below x/R.
 prev=1;cur=diag[0]*R-x;last=1;count=0
 if cur:count+=cur<0;last=1 if cur>0 else -1
 t=(off*R)**2
 for d in diag[1:]:
  new=(d*R-x)*cur-t*prev;prev,cur=cur,new
  if cur:
   sign=1 if cur>0 else -1;count+=sign!=last;last=sign
 return count

def openchain(n,h):
 p,q=h.numerator,h.denominator;assert n>=2 and p>0
 # T=hI - lower shift. q^2 T^T T integer tridiagonal with positive spectrum.
 diag=[p*p+q*q]*(n-1)+[p*p];off=-p*q;lo=hi=F(0)
 # All eigenvalues have 0<=lambda<=(p+q)^2.
 a0=0;b0=(p+q)**2*R
 assert sturm_count(diag,off,a0)==0 and sturm_count(diag,off,b0)==n
 # Partition dyadic intervals by Sturm count, splitting only those with eigenvalues.
 stack=[(a0,b0,0,n)];done=0
 while stack:
  a,b,ca,cb=stack.pop();assert ca<cb
  if b-a<=1:
   l,u=sqrt_interval(F(a,R),F(b,R));lo+=(cb-ca)*l/q;hi+=(cb-ca)*u/q;done+=cb-ca;continue
  m=(a+b)//2;cm=sturm_count(diag,off,m);assert ca<=cm<=cb
  if cm>ca:stack.append((a,m,ca,cm))
  if cb>cm:stack.append((m,b,cm,cb))
 assert done==n
 return -hi,-lo
if __name__=='__main__':
 inp=json.load(open('inputs.json'));rows=[]
 for d in sorted(inp['rows'],key=lambda x:x['id']):
  if not d['id'].startswith('TFIsing/chain_'):continue
  n=d['n'];h=F(str(d['params']['h']));bc=d['boundary'];lo,hi=(periodic if bc=='P' else openchain)(n,h);assert lo<=hi
  e=d['best'].get('exact') or d['best'].get('variational');print(d['id'],lo,hi,float(lo),float(hi),'width',float(hi-lo),'listed',e['energy'],flush=True)
  rows.append({'id':d['id'],'n':n,'boundary':bc,'h':str(h),'pauli_total_lower':str(lo),'pauli_total_upper':str(hi),'pauli_site_lower':str(lo/n),'pauli_site_upper':str(hi/n),'comparator_method':e['method'],'comparator_type':'existing deterministic exact reference calibration','comparator_total':e['energy'],'comparator_sigma':e['sigma'],'source_blob_sha':d['sha']})
 with open('chain_bounds.csv','w') as f:w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
 assert len(rows)==7
