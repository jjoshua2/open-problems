from fractions import Fraction as F
from itertools import product,combinations
from math import floor as ffloor
import json
D=10**12
def fl(x,d=D):return F(x.numerator*d//x.denominator,d)
def fr(x):return F(str(x))
def ident(d):return [[F(int(i==j)) for j in range(d)]for i in range(d)]
def inv(A):
 d=len(A);M=[list(A[i])+ident(d)[i] for i in range(d)]
 # For symmetric positive definite, no pivoting required. Positive pivots prove SPD.
 for k in range(d):
  p=M[k][k];assert p>0,(k,p,A)
  M[k]=[z/p for z in M[k]]
  for i in range(d):
   if i==k:continue
   c=M[i][k]
   if c:M[i]=[x-c*y for x,y in zip(M[i],M[k])]
 return [r[d:] for r in M]
def roundlo(A):
 d=len(A);B=[[fl(A[i][j])-F(d,D)*int(i==j) for j in range(d)] for i in range(d)]
 assert all(A[i][i]-B[i][i]>=sum(abs(A[i][j]-B[i][j]) for j in range(d) if i!=j) for i in range(d))
 assert all(B[i][j]==B[j][i] for i in range(d) for j in range(d))
 return B
def sector(ns,a):
 bs=list(product(*[[b for b in range(4) if b.bit_count()==n] for n in ns]));d=len(bs)
 H=[[F(0) for j in range(d)]for i in range(d)];deltas=[];look={b:i for i,b in enumerate(bs)}
 for i,b in enumerate(bs):
  deltas.append(sum((x&1)-((x>>1)&1) for x in b))
  for j,x in enumerate(b):
   if x in (1,2):
    c=list(b);c[j]=3-x;H[i][look[tuple(c)]]=-a
 return H,deltas
def dimer_prove(ns,a,w,g,L,M):
 H,delta=sector(ns,a);n=sum(ns);d=len(H);W=w/2;C2=g*g/8;center=-g*g*n*n/(4*w)
 if d==1:
  exact=center-C2*delta[0]**2/W
  assert L<=exact
  return dict(ns=list(ns),floor=str(exact),analytic=True)
 lam=L-center
 # Q tail lower: reserve half of relative oscillator, complete square with remaining half.
 Dtail=W*(M+1)/2-2*C2*max(x*x for x in delta)/W-a*sum(x==1 for x in ns)
 assert Dtail>lam
 # Boundary correction to P from exact C²(M+1) Δ²/(Dtail−λ).
 correction=ident(d)
 for i in range(d):
  correction[i][i]=C2*(M+1)*delta[i]**2/(Dtail-lam)
 min_pivot=None
 for k in range(M,-1,-1):
  A=[[H[i][j]+(W*k-lam)*int(i==j)-correction[i][j] for j in range(d)]for i in range(d)]
  S=roundlo(A);I=inv(S)
  # Next Schur correction: exact sqrt factor squared and rational diagonal product.
  correction=[[C2*k*delta[i]*I[i][j]*delta[j] for j in range(d)]for i in range(d)]
  # record positive diagonal as crude diagnostic, not proof
  q=min(S[i][i] for i in range(d));min_pivot=q if min_pivot is None else min(min_pivot,q)
 return dict(ns=list(ns),floor=str(L),analytic=False,M=M,tail=str(Dtail),min_diag=str(min_pivot))
def atan_bounds(x):
 s=sum(((-1)**j*x**(2*j+1)/F(2*j+1) for j in range(24)),F(0))
 return s,s+x**49/49
al,ah=atan_bounds(F(1,5));bl,bh=atan_bounds(F(1,239));pi=F(3141592653589793,10**15)
assert 16*al-4*bh>=pi and 16*ah-4*bl<F(3141592653589794,10**15)
def cos_upper(x):
 assert 0<=x<=pi
 term=F(1);out=term
 for j in range(1,21):
  term*= -x*x/F((2*j-1)*(2*j));out+=term
 return out
def free(L,b,n):
 angles=[F(j,L+1)*pi for j in range(1,n+1)] if b=='O' else [F(2*j,L)*pi for j in sorted(min(i,L-i) for i in range(L))[:n]]
 return -2*sum((cos_upper(x) for x in angles),F(0))
def combine(vals,n,edges,ends,c,s,mu):
 E=min(F(q['floor'])-mu*sum(q['ns']) for q in vals)
 E1=min(-c*j*j-mu*j for j in range(2 if s else 3))
 return edges*E+ends*E1+2*n*mu
def electronic_prove(ns,a,w,g,approx):
 H,delta=sector(ns,a);n=sum(ns);c=g*g/(2*w);d=len(H)
 L=fl(fr(approx),10**6)-F(1,10**5)
 A=[[H[i][j]+(-c*(n*n+delta[i]**2)/2-L)*int(i==j) for j in range(d)]for i in range(d)]
 inv(A)
 return dict(ns=list(ns),floor=str(L))
def small_hubbard(L,w,g,up,dn):
 import numpy as np
 assert L==4
 configs=[sum(1<<i for i in c) for c in combinations(range(L),up)];cfgd=[sum(1<<i for i in c) for c in combinations(range(L),dn)]
 basis=list(product(configs,cfgd));look={b:i for i,b in enumerate(basis)};d=len(basis);c=g*g/w;H=[[F(0) for j in range(d)]for i in range(d)]
 for k,b in enumerate(basis):
  H[k][k]=-c*(up+dn+2*(b[0]&b[1]).bit_count())
  for si,bits in enumerate(b):
   for i in range(L):
    j=(i+1)%L
    if (bits>>i&1)==(bits>>j&1):continue
    v=list(b);v[si]=bits^(1<<i)^(1<<j)
    mid=((1<<max(i,j))-(1<<(min(i,j)+1)))
    sign=(-1)**((bits&mid).bit_count());H[k][look[tuple(v)]]-=sign
 approx=np.linalg.eigvalsh(np.array(H,float))[0];Lb=fl(fr(approx),10**6)-F(1,10**6)
 inv([[H[i][j]-Lb*int(i==j) for j in range(d)]for i in range(d)])
 return Lb
def main():
 from screen import electronic_sectors
 rows=[json.loads(l) for l in open('metadata.jsonl')];screen=json.load(open('screen.json'));out=[];cache={}
 for raw,x in zip(rows,screen):
  assert raw['id']==x['id'];p=raw['params'];n=raw['n'];b=raw['boundary'];s=p['spinless'];w=fr(p['w']);g=fr(p['g']);ns=[p['N']] if s else [p['N_up'],p['N_dn']];Ne=sum(ns)
  edges=n if b=='P' else n-1;ends=0 if b=='P' else 2;c=g*g/(2*w)
  assert 2*(edges)+ends==2*n and p['t']==1
  K=sum((free(n,b,j) for j in ns),F(0));K=fl(K)
  baseline=K-2*c*(Ne if s else Ne+2*min(ns))
  best=baseline;result=dict(id=x['id'],sha=raw['sha'],kinetic=str(K),baseline=str(fl(baseline,10**6)),listed=x['listed'])
  if x['electronic']['a']:
   a=fr(x['electronic']['a']);mu=fl(fr(x['electronic']['mu']),10**6);e=[electronic_prove(nss,a,w,g,y) for nss,y in electronic_sectors(s,float(w),float(g),float(a))]
   E=(1-a)*K+combine(e,Ne,edges,ends,c,s,mu)
   result['electronic']=dict(a=str(a),mu=str(mu),sectors=e,floor=str(fl(E,10**6)))
   best=max(best,E)
  if x['phonon']['a']:
   a=fr(x['phonon']['a']);mu=fl(fr(x['phonon']['mu']),10**6);key=(s,w,g,a)
   if key not in cache:
    vv=[]
    for nss,y in x['phonon']['vals']:
     L=fl(fr(y),10**6)-F(1,100000)
     for M in [48,64,96,128]:
      try:v=dimer_prove(nss,a,w,g,L,M);break
      except AssertionError:
       if M==128:raise
     vv.append(v)
    cache[key]=vv
   vv=cache[key]
   E=(1-a)*K+combine(vv,Ne,edges,ends,c,s,mu)
   result['phonon']=dict(a=str(a),mu=str(mu),sectors=vv,floor=str(fl(E,10**6)))
   best=max(best,E)
  if n==4:
   E=small_hubbard(n,w,g,*ns);result['full_electronic']=str(E);best=max(best,E)
  result['lower']=str(fl(best,10**6));assert float(best)<=x['listed']+1e-6
  print(result['id'],float(F(result['baseline'])),float(F(result['lower'])),result['listed'],flush=True);out.append(result)
 json.dump(out,open('certified.json','w'),indent=2)
if __name__=='__main__':main()
