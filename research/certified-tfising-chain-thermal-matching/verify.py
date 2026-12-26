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

CHAIN_CSV="id,n,boundary,h,pauli_total_lower,pauli_total_upper,pauli_site_lower,pauli_site_upper,comparator_method,comparator_type,comparator_total,comparator_sigma,source_blob_sha\nTFIsing/chain_10_O_1,10,O,1,-3485079609296081/281474976710656,-217817475580997/17592186044416,-3485079609296081/2814749767106560,-217817475580997/175921860444160,ED,existing deterministic exact reference calibration,-12.381489999654734,,8fcaee5631b01b641812728017de234ddbdebbdc\nTFIsing/chain_10_P_1,10,P,1,-1799315621645577/140737488355328,-449828905411393/35184372088832,-1799315621645577/1407374883553280,-449828905411393/351843720888320,Exact solution,existing deterministic exact reference calibration,-12.784906442999322,,517f3246dedb5f7fe1c5571d24c9477d768a1d38\nTFIsing/chain_200_O_1,200,O,1,-71574915565032053/281474976710656,-17893728891257005/70368744177664,-71574915565032053/56294995342131200,-3578745778251401/2814749767106560,Exact solution,existing deterministic exact reference calibration,-254.28518159,,4a0c0a12901060c587057188c433f87afd9c832f\nTFIsing/chain_32_P_0.5,32,P,1/2,-4789778208450911/140737488355328,-4789778208450895/140737488355328,-4789778208450911/4503599627370496,-4789778208450895/4503599627370496,Exact solution,existing deterministic exact reference calibration,-34.03342111916819,,e87d09dcc0b0b6561f41242c122cd73c4b34ef39\nTFIsing/chain_32_P_1,32,P,1,-5736464598514177/140737488355328,-5736464598514161/140737488355328,-5736464598514177/4503599627370496,-5736464598514161/4503599627370496,Exact solution,existing deterministic exact reference calibration,-40.76003249419223,,3129ebbadc679638c90d35173fd3b16c396e03f8\nTFIsing/chain_8_P_0.5,8,P,1/2,-598773430991293/70368744177664,-598773430991291/70368744177664,-598773430991293/562949953421312,-598773430991291/562949953421312,ED,existing deterministic exact reference calibration,-8.509082235140285,,ff052fdf24c6206db80b10e0d409d2cc6c977ff5\nTFIsing/chain_8_P_2,8,P,2,-2395093723965169/140737488355328,-2395093723965165/140737488355328,-2395093723965169/1125899906842624,-2395093723965165/1125899906842624,ED,existing deterministic exact reference calibration,-17.018164470280535,,7c840e3e3037e1aaa10371ccca0a49b051cac4ac\n"

from io import StringIO
from functools import lru_cache
import sys
D=1<<96
def down(x):return F(x*D//1,D)
def up(x):return -down(-x)
def iv(x): return (down(F(x)),up(F(x)))
def add(a,b):return (down(a[0]+b[0]),up(a[1]+b[1]))
def mul(a,b):
 vals=[x*y for x in a for y in b];return (down(min(vals)),up(max(vals)))
def div(a,b):
 assert b[0]>0
 vals=[x/y for x in a for y in b];return (down(min(vals)),up(max(vals)))
@lru_cache(None)
def expminus(x):
 assert x>=0
 # For x>=128, e^-x <= 2^-128 < D^-1, since e>2
 if x>=128:return (F(0),F(1,D))
 m=0
 while x>1:x/=2;m+=1
 # alternating, exact Taylor at <=1, 34 terms enough for 96-bit mantissa
 s=F(1);term=F(1)
 for k in range(1,35):
  term*=(-x)/k;s+=term
 lo,hi=down(s+term*(-x)/35),up(s)
 assert 0<=lo<=hi<=1
 for _ in range(m):lo,hi=down(lo*lo),up(hi*hi)
 return lo,hi
def exrange(x):return expminus(x[1])[0],expminus(x[0])[1]
def sumiv(modes):
 return sum(s[0] for s in modes),sum(s[1] for s in modes)
@lru_cache(None)
def modes(n,h,bound,anti=True):
 # finite open h=1 exactly: T^T T eigenvectors solve sine recurrence
 if bound=='O':
  assert h==1
  rs=[F(2*j+1,2*n+1) for j in range(n)]
 else:
  rs=[min(F(2*k+int(anti),n),2-F(2*k+int(anti),n)) for k in range(n)]
 out=[]
 for r in rs:
  a,b=cosine_rational_pi(r)
  l,u=sqrt_interval(max(F(0),h*h+1-2*h*b),h*h+1-2*h*a)
  if h==1 and r==0:l=u=F(0)
  out.append((l,u))
 return tuple(out)
def sector(m,T,parity,R):
 # Z and U numerator for excitation energy 2 sum selected s; use parity DP
 Z=[iv(1),iv(0)];X=[iv(0),iv(0)]
 S=sumiv(m)
 for s in m:
  w=exrange((2*s[0]/T,2*s[1]/T));d=(2*s[0],2*s[1])
  Z,X=([add(Z[p],mul(w,Z[1-p])) for p in range(2)],
       [add(X[p],mul(w,add(X[1-p],mul(d,Z[1-p])))) for p in range(2)])
 w=exrange(((R-S[1])/T,(R-S[0])/T))
 return mul(w,Z[parity]),mul(w,add(X[parity],mul((R-S[1],R-S[0]),Z[parity])))
def thermal(n,h,bound,T):
 assert T>0
 if bound=='O':
  E=iv(0)
  for s in modes(n,h,bound):
   w=exrange((2*s[0]/T,2*s[1]/T))
   # -s tanh(s/T): tanh positive increasing, exploit endpoint interval
   tanh=(max(F(0), (1-w[1])/(1+w[1])),(1-w[0])/(1+w[0]))
   E=add(E,mul((-s[1],-s[0]),tanh))
  return E
 me=modes(n,h,bound,True);mo=modes(n,h,bound,False)
 R=max(sumiv(me)[1],sumiv(mo)[1])
 ze,ee=sector(me,T,0,R)
 # for periodic Majoranas det(T)=h^n-1 -> vacuum even if positive;
 # physical odd spin parity selects odd excitations when h>1, otherwise even.
 zo,eo=sector(mo,T,int(h>1),R)
 # for h=1, exact zero mode turns either parity branch into same result
 if h==1: assert (zo,eo)==sector(mo,T,1,R)
 e=div(add(ee,eo),add(ze,zo))
 return e[0]-R,e[1]-R
def f6(x):return x*10**6//1
def cert(h,n,b,E):
 a=h/2;q=2*min(F(1),a)**2;c=1+a*a if a<=1 else 2*a
 B=tuple((e+a*(2*n-2*b))/b for e in E)
 return max(F(0), -(B[1]+c)/q), max(F(0), -(B[0]+c)/q)
def regular_trial(z,h):
 assert z>=1 and h>0
 a=min(F(1),h/z);w=1-a*a
 r=a*a/(4*((z-1)*w+h*a))
 sn=2*r/(1+r*r);cs=(1-r*r)/(1+r*r)
 assert sn>0 and sn*sn+cs*cs==1
 E=-(w+a*a*sn)/2-(z-1)*w*cs*cs/2-h*a*cs
 c=1+(h/z)**2 if h<=z else 2*h/z
 q=2*min(F(1),h/z)**2
 delta=-z*c/2-E
 assert delta>0
 return E,2*delta/(z*q),delta/F('0.693148')
def witness_check(a):
 c=1+a*a if a<=1 else 2*a
 q=2*min(F(1),a)**2
 # |s><s| has diag middle=1/2 and offdiag middle=-1/2.
 # partial transpose moves offdiag to corners. P's 2x2 blocks
 # are guaranteed PSD iff diag and determinant nonnegative.
 P=((c-2*a,-1+q/2,c+2*a),(c-q/2,-1,c-q/2))
 for x,y,z in P:assert x>=0 and z>=0 and x*z>=y*y
 assert q>0
 return c,q
def open_highfield(L,h):
 z=4;a=h/z
 assert L>=2 and a>=1
 n=L*L
 V=[(x,y) for x in range(L) for y in range(L)]
 B={frozenset((v,(v[0]+dx,v[1]+dy))) for v in V for dx,dy in [(1,0),(0,1)] if (v[0]+dx,v[1]+dy) in V}
 assert len(B)==2*L*(L-1)
 path=[(x,y) for x in range(L) for y in (range(L) if x%2==0 else range(L-1,-1,-1))]
 assert set(path)==set(V) and len(set(path))==n
 M={frozenset(path[k:k+2]) for k in range(0,n-1,2)}
 assert M<=B and len(set().union(*M))==2*len(M)
 r=1/(4*h);sn=2*r/(1+r*r);cs=(1-r*r)/(1+r*r)
 m=len(M);E=-h*(n-2*m)-2*m*h*cs-m*sn
 c,q=witness_check(a)
 # Since c=2a and residual h-a*deg_i≥0, PPT floor -hn.
 assert c*len(B)+a*(z*n-2*len(B))==h*n
 gap=-h*n-E;assert gap>0
 out=[]
 for T in (F(0),F(1,50),F(1,25),F(1,20),F(1,10)):
  N=max(F(0),(gap-n*F('0.693148')*T)/(len(B)*q))
  out.append([str(T),f6(N),-((-2*len(B)*N.numerator)//N.denominator)])
 return dict(id=f'TFIsing/square_{n}_O_{h}',n=n,b=len(B),m=m,trial_Etotal=str(E),ground_mean_N_floor=f6(gap/(len(B)*q)),entropy_threshold_micro=f6(gap/(n*F('0.693148'))),points=out)
def run():
 l2=sum(F(2, (2*j+1)*3**(2*j+1)) for j in range(20))
 assert l2+F(2,41*3**41)/F(8,9)<F('0.693148')
 rows=[]
 for v in csv.DictReader(StringIO(CHAIN_CSV)):
  n=int(v['n']);h=F(v['h']);bound=v['boundary'];b=n if bound=='P' else n-1
  L,U=F(v['pauli_total_lower']),F(v['pauli_total_upper'])
  m=modes(n,h,bound);S=sumiv(m)
  assert -S[1]<=U and -S[0]>=L
  # bracket agrees independently within certified mode rounding widths
  assert L<=-S[0] and -S[1]<=U
  base=cert(h,n,b,(L,U))[0]
  a=h/2;q=2*min(F(1),a)**2;c=1+a*a if a<=1 else 2*a
  threshold=(-U-a*(2*n-2*b)-b*c)/(n*F('0.693148'))
  assert base>0 and threshold>0
  # Monotone finite Gibbs U(T). Bisect integer grid 1e-4.
  lo,hi=0,20000
  assert cert(h,n,b,thermal(n,h,bound,F(hi,10000)))[1]==0
  while hi-lo>1:
   mid=(lo+hi)//2;N=cert(h,n,b,thermal(n,h,bound,F(mid,10000)))
   if N[0]>0:lo=mid
   elif N[1]==0:hi=mid
   else:raise AssertionError("interval straddles witness sign")
  end=thermal(n,h,bound,F(lo,10000));fail=thermal(n,h,bound,F(hi,10000))
  assert cert(h,n,b,end)[0]>0 and cert(h,n,b,fail)[1]==0
  pts=[]
  for T in (F(0),F(1,20),F(1,10),F(1,5),F(3,10),F(1,2),F(1)):
   Ei=(L,U) if T==0 else thermal(n,h,bound,T)
   N=cert(h,n,b,Ei)[0]
   Nold=cert(h,n,b,(L,U+n*F('0.693148')*T))[0]
   pts.append(dict(T=str(T),E=[str(x) for x in Ei],negativity_floor=f6(N),entropy_floor=f6(Nold),min_entangled_bonds=-((-2*b*N.numerator)//N.denominator)))
  row=dict(id=v['id'],n=n,b=b,boundary=bound,h=str(h),ground_negativity_floor=f6(base),entropy_threshold_micro=f6(threshold),thermal_sufficient_1e4=lo,first_witness_nonpositive_1e4=hi,energy_bracket_at_threshold=[str(x) for x in end],energy_bracket_at_next=[str(x) for x in fail],points=pts)
  rows.append(row)
 # exact general dimer calibration and limits; h=0 intentionally fails strict.
 demo=[]
 for z in [1,2,4,6]:
  for h in [F(1,100),F(z,2),F(z),F(z*2),F(100)]:
   E,N,T=regular_trial(z,h);demo.append([z,str(h),str(E),str(N),str(T)])
 for a in [F(1,100),F(1,2),F(1),F(2),F(7)]:
  witness_check(a)
 high=[open_highfield(L,F(4)) for L in [11,12,21]]
 print(json.dumps(dict(rows=rows,generic_dimer=demo,open_highfield=high),indent=2))
def sourcecheck(path):
 import hashlib
 S=json.load(open(path))
 C={v['id']:v for v in csv.DictReader(StringIO(CHAIN_CSV))}
 assert len(S)==20 and len({(v['id'],v['ref']) for v in S})==20
 for v in S:
  raw=v['raw'].encode();sha=hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()
  assert sha==v['sha']==v['expected']
  d=json.loads(v['raw'],parse_float=F);I=v['id']
  assert d['instance_id']==I and d['model']=='TFIsing' and v['path']=='data/'+I+'.json'
  if I in C:
   x=C[I]
   assert d['n_sites']==int(x['n']) and d['boundary']==x['boundary'] and d['params']['h']==F(x['h']) and d['lattice']=='chain' and sha==x['source_blob_sha']
  else:
   assert I in {f'TFIsing/square_{L*L}_O_4' for L in [11,12,21]}
   assert d['n_sites']==int(I.split('_')[1]) and d['params']['h']==4 and d['boundary']=='O' and d['lattice']=='square'
 assert set(v['ref'] for v in S)=={'8f93cdc52874c5da118c520485f6ce9b5d2eda16','main'}
if __name__=='__main__':
 if len(sys.argv)==2:sourcecheck(sys.argv[1])
 else:assert len(sys.argv)==1
 run()
