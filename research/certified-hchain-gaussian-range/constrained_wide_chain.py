"""One-electron range-separated electrostatic lower in an uncontracted Cartesian superset.
Long Coulomb erf PSD; bound exact finite orbital subspaces by relaxation of contractions/spherical harmonics.
Axisymmetric m-block coordinates explicitly span full Cartesian polynomials.
"""
import numpy as np,math,json,sys,os
from fractions import Fraction as F
from functools import lru_cache
from scipy.linalg import eigh
from ival_ld import I,PI,D,U,pos,expneg

from matrix_ld import mm,trans
def get(a):return I.rational(a)
def power(a,n):
 if n<0:return I(1)/power(a,-n)
 z=I(1)
 for _ in range(n):z=z*a
 return z
def factorial(n):return math.factorial(n)
def moment2(n):
 return F(factorial(2*n),4**n*factorial(n))
from boys_ld import boys
def array(vals):
 return I(np.array([x.l for x in vals]),np.array([x.h for x in vals]))
def basis(name):
 rows=json.load(open('basis_sources.json'));a=next(x for x in rows if x['name']==name);shells=[];l=None
 for line in a['body'].splitlines():
  w=line.split()
  if not w or w[0].startswith('#'):continue
  if w[0]=='H':l='SPDFGHI'.index(w[1]);continue
  assert l is not None;shells.append((l,F(w[0])))
 shells=sorted(set(shells))
 # All uncontracted primitive functions at each exponent l; m≥0: p_rho=m+2k, axial degree j=l-m-2k.
 blocks={}
 for l,a in shells:
  for m in range(l+1):
   for k in range((l-m)//2+1):
    j=l-m-2*k;blocks.setdefault(m,[]).append((a,m+2*k,j))
 return blocks,a
def contraction(name,m,block,N):
 # Exactly span the normalized radial contractions and regular solid harmonic
 # rho**m * r**(l-m) * derivative(P_l,m)(z/r). Each column can have any
 # nonzero overall factor, including omitting angular and shell constants.
 sources=json.load(open('basis_sources.json'))
 src=next(a for a in sources if a['name']==name)
 shells=[]
 for line in src['body'].splitlines():
  w=line.split()
  if not w or w[0].startswith('#'):continue
  if w[0]=='H':shells.append(('SPDFGHI'.index(w[1]),[]));continue
  shells[-1][1].append([F(x.replace('D','E')) for x in w])
 columns=[]
 for l,prims in shells:
  if l<m:continue
  poly={}
  # P_l(x)=2^-l sum_t (-1)^t (2l-2t)!/(t!(l-t)!(l-2t)!) x^(l-2t)
  for t in range((l-m)//2+1):
   n=l-2*t
   coeff=F((-1)**t*factorial(2*l-2*t),2**l*factorial(t)*factorial(l-t)*factorial(n-m))
   for k in range(t+1):
    po=m+2*k;j=n-m+2*(t-k)
    poly[po,j]=poly.get((po,j),F(0))+coeff*math.comb(t,k)
  assert poly and all(po+j==l for po,j in poly)
  for c in range(1,len(prims[0])):
   col=[I(0) for _ in block]
   for row in prims:
    a,coeff=row[0],row[c]
    radialnorm=power(get(a).sqrt().sqrt(),2*l+3)
    for (po,j),cc in poly.items():
     idx=block.index((a,po,j));col[idx]+=get(coeff*cc)*radialnorm
   columns.append(col)
 assert columns
 lo=np.zeros((len(block),len(columns)),dtype=np.longdouble);hi=lo.copy()
 for c,col in enumerate(columns):
  for i,v in enumerate(col):lo[i,c]=v.l;hi[i,c]=v.h
 return I(np.kron(np.eye(N),lo),np.kron(np.eye(N),hi))
def zpoly(j,k,P,Q):
 if j<0 or k<0:return []
 out=[]
 for i in range(j+k+1):
  out.append(sum((math.comb(j,u)*math.comb(k,i-u)*power(P,j-u)*power(Q,k-i+u) for u in range(max(0,i-k),min(j,i)+1)),I(0)))
 return out
def radial(M,p):
 assert M>=0
 return factorial(M)/(2*power(p,M+1))
def axial(j,k,p,P,Q):
 if j<0 or k<0:return I(0)
 c=zpoly(j,k,P,Q);return sum((a*get(moment2(i//2))/power(p,i//2) for i,a in enumerate(c) if i%2==0),I(0))/p.sqrt()
def normalize(A,S):
 norm=(I(np.diag(S.l),np.diag(S.h))).sqrt()
 return A/(norm[:,None]*norm[None,:])
def spectral_levels(A,S,nocc):
 vals,X=eigh(A.mid(),S.mid());X=I(X)
 B=mm(mm(trans(X),A),X);M=mm(mm(trans(X),S),X)
 # For symmetric E, weighted Young inequality gives
 # +/-E <= diag(r_i), r_i=sum_j |E_ij| w_j/w_i, for any positive w.
 # Numerical Perron vectors propose weights; all bounds checked by intervals.
 def absres(R):return np.maximum(abs(R.l),abs(R.h))
 E=absres(M-I(np.eye(len(vals))));F=absres(B-I(np.diag(vals)))
 def weights(E):
  w=np.ones(len(vals),dtype=np.longdouble)
  for _ in range(50):
   z=E@w
   if not np.max(z)>0:break
   w=np.maximum(z/np.max(z),np.longdouble('1e-12'))
  return w
 def rowerr(E,w):
  return (I(E)*I(w[None,:])/I(w[:,None])).sum(1).h
 ones=np.ones(len(vals),dtype=np.longdouble)
 sw=[ones,weights(E),np.sqrt(weights(E))]
 bw=[ones,weights(F),np.sqrt(weights(F))]
 # Find a positive proposed weight vector w with (diag(target)-E)w>0.
 # The solve is heuristic only. Exact row inequalities certify each proposal.
 def propose(E,target):
  try:w=np.linalg.solve(np.diag(np.asarray(target,float))-np.asarray(E,float),np.ones(len(vals)))
  except np.linalg.LinAlgError:return None
  if not np.all(np.isfinite(w)) or np.min(w)<=0:return None
  return np.asarray(w/np.max(w),dtype=np.longdouble)
 n=min(nocc,len(vals))
 for delta in [1e-6,1e-5,1e-4,1e-3,.003,.01,.03,.1,.3]:
  target=np.full(len(vals),.98);target[:n]=delta
  w=propose(E,target)
  if w is not None:sw.append(w)
 for delta in [1e-6,1e-5,1e-4,1e-3,.003,.01,.03,.1,.3]:
  for frac in [.25,.5,.9]:
   target=delta+frac*np.maximum(vals-vals[n-1],0)
   w=propose(F,target)
   if w is not None:bw.append(w)

 # Increase weights of low eigenvalues to lower their own error;
 # high positive-energy directions can absorb a somewhat larger error.
 for c in [1,3,10,30]:
  w=1/(1+np.maximum(vals-vals[0],0)*c)
  bw.append(np.asarray(w,dtype=np.longdouble))
 best=None
 for ws in sw:
  es=rowerr(E,ws)
  if np.max(es)>=1:continue
  for wb in bw:
   eb=rowerr(F,wb)
   v=I(vals)-I(eb);den=I(D(np.where(v.l<0,1-es,1+es)),U(np.where(v.l<0,1-es,1+es)));out=np.sort((v/den).l)
   # choose strongest sum of the lowest up to 15 levels (proposal only).
   score=float(np.sum(out[:min(nocc,len(out))]))
   if best is None or score>best[0]:
    best=(score,out,dict(es=float(np.max(es)),eb=float(np.max(eb)),low_es=float(np.max(es[:min(10,len(es))])),low_eb=float(np.max(eb[:min(10,len(eb))])),lowest=float(vals[0]),dim=len(vals),weighted=True))
 if best is None:raise AssertionError((len(vals),float(np.max(rowerr(E,ones))),float(np.max(rowerr(E,weights(E))))))
 return best[1],best[2]

def run(N,R,name,mus):
 RR=F(R);R=get(RR);mus=[F(x) for x in mus];blocks,origin=basis(name)
 # Pair primitive x/y angular product: same m, p_rho1+p_rho2 is always even.
 @lru_cache(None)
 def common(a,b,d):
  a,b=get(a),get(b);p=a+b;d=R*d;P=b*d/p;Q=P-d;sep=expneg((a*b/p)*d.sq())
  return a,b,p,P,Q,sep
 @lru_cache(None)
 def st(a1,p1,j1,a2,p2,j2,d,m):
  a,b,p,P,Q,sep=common(a1,a2,d);M=(p1+p2)//2
  tr=radial(M,p);oz=axial(j1,j2,p,P,Q)
  c0=p1*p2+m*m
  txy=(c0*radial(M-1,p) if c0 else I(0))-2*(p1*b+p2*a)*tr+4*a*b*radial(M+1,p)
  tz=(j1*j2*axial(j1-1,j2-1,p,P,Q) if j1*j2 else I(0))
  if j1:tz-=2*b*j1*axial(j1-1,j2+1,p,P,Q)
  if j2:tz-=2*a*j2*axial(j1+1,j2-1,p,P,Q)
  tz+=4*a*b*axial(j1+1,j2+1,p,P,Q)
  return tr*oz*sep,(txy*oz+tr*tz)*sep/2
 # Precompute all nuclear-center offsets at once and long/short Boys for all needed orders.
 @lru_cache(None)
 def all_boys(a1,a2,d):
  a,b,p,P,Q,sep=common(a1,a2,d)
  offs=np.arange(-N+1,N);DD=P-R*I(offs);x=p*DD.sq()
  u=array([get(mu)/(p+get(mu).sq()).sqrt() for mu in mus]);us=u[:,None]
  maxm=2*max(p+j for block in blocks.values() for a,p,j in block)
  vals=[]
  for order in range(maxm+1):
   v=boys(x,order);w=power(us,2*order+1)*boys(x[None,:]*us.sq(),order)
   vals.append(pos(v[None,:]-w))
  return DD,vals
 @lru_cache(None)
 def vac(a1,p1,j1,a2,p2,j2,d):
  a,b,p,P,Q,sep=common(a1,a2,d);M=(p1+p2)//2;DD,bs=all_boys(a1,a2,d)
  c=zpoly(j1,j2,P,Q);out=I(np.zeros((len(mus),2*N-1)))
  for j,cc in enumerate(c):
   for v in range(0,j+1,2):
    q=j-v;h=M+v//2
    term=sum((math.comb(h,k)*((-1)**k)*bs[q+k] for k in range(h+1)),I(0))
    out+=cc*math.comb(j,v)*get(moment2(v//2))/power(p,v//2)*power(-DD,q)*term
  return out*radial(M,p)*sep*(2/PI.sqrt())
 params=[(im,q) for im,lam in enumerate(mus) for q in ([F(1)] if lam==0 else [F(4,5),F(9,10),F(1),F(11,10),F(6,5)])]
 assert F(0) in mus
 full_index=mus.index(F(0))
 alllevels=[[] for _ in params]; checks=[[] for _ in params]
 for m,block in blocks.items():
  bs=len(block);dim=N*bs
  sl=np.zeros((dim,dim),dtype=np.longdouble);sh=sl.copy();tl=sl.copy();th=sl.copy();vl=np.zeros((len(mus),dim,dim),dtype=np.longdouble);vh=vl.copy()
  for i in range(dim):
   atom1,k1=divmod(i,bs);a1,p1,j1=block[k1]
   for j in range(i,dim):
    atom2,k2=divmod(j,bs);a2,p2,j2=block[k2];d=atom2-atom1
    S,T=st(a1,p1,j1,a2,p2,j2,d,m);V=vac(a1,p1,j1,a2,p2,j2,d)[:,N-1-atom1:2*N-1-atom1].sum(1)
    sl[i,j]=sl[j,i]=S.l;sh[i,j]=sh[j,i]=S.h;tl[i,j]=tl[j,i]=T.l;th[i,j]=th[j,i]=T.h;vl[:,i,j]=vl[:,j,i]=V.l;vh[:,i,j]=vh[:,j,i]=V.h
  S=I(sl,sh);T=I(tl,th);C=contraction(name,m,block,N);S=mm(mm(trans(C),S),C);Sn=normalize(S,S)
  for ix,(i,q) in enumerate(params):
   Raw=T-get(q)*I(vl[i],vh[i])-get(1-q)*I(vl[full_index],vh[full_index]); A=normalize(mm(mm(trans(C),Raw),C),S)
   try:
    v,q=spectral_levels(A,Sn,N//2);alllevels[ix].extend(np.repeat(v,1 if m==0 else 2));checks[ix].append(dict(m=m,**q))
   except (AssertionError,np.linalg.LinAlgError,ValueError) as exc:
    checks[ix].append(dict(m=m,error=str(exc)));print('FAIL',m,mus[i],q,exc,flush=True)
  print('block',m,'dim',dim,'kcache',vac.cache_info(),flush=True)
 out=[]
 for ix,(i,q) in enumerate(params):
  lam=mus[i]
  if any('error' in x for x in checks[ix]):continue
  vals=sorted(alllevels[ix]);assert N%2==0 and len(vals)>=N//2
  for factor in ([F(1)] if lam==0 else [F(1),F(5,4),F(3,2),F(2)]):
   mu=lam*factor
   # eta=q times identical spherical Gaussian per nucleus. Its convolution with
   # erf(mu r)/r has lambda, while eta-eta convolution has lambda2.
   # factor=1 is a point reference (nu=infinity).
   l2=I(0) if lam==0 else 1/(2/get(lam).sq()-1/get(mu).sq()).sqrt()
   C=-(N*get(mu)+N*get(q*q)*l2)/PI.sqrt()
   for k in range(1,N):
    d=R*k
    C+=(N-k)*(1/d-get(q*q)*(2*l2/PI.sqrt())*boys((l2*d).sq(),0))
   floor=(C+2*I(np.array(vals[:N//2])).sum())/N
   row=dict(N=N,R=str(RR),basis=name,mu=str(mu),lambda_attraction=str(lam),q=str(q),gaussian_ref_factor=str(factor),primitive_relaxation=False,contracted_spherical=True,lower=float(floor.l),checks=checks[ix],constant=float(C.l/N))
   out.append(row);print(row,flush=True)
 return out
if __name__=='__main__':
 name=sys.argv[1];N=int(sys.argv[2]);R=sys.argv[3];mus=sys.argv[4:] or ['0','1/5','1/3','1/2','3/4','1']
 r=run(N,R,name,mus);json.dump(r,open(f'constrainedwide_{name}_{N}_{R}'+('_alt' if os.environ.get('ALT')=='1' else '')+'.json','w'),indent=2)
