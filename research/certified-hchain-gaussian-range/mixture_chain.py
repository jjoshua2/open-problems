"""One-electron range-separated electrostatic lower in an uncontracted Cartesian superset.
Long Coulomb erf PSD; bound exact finite orbital subspaces by relaxation of contractions/spherical harmonics.
Axisymmetric m-block coordinates explicitly span full Cartesian polynomials.
"""
import numpy as np,math,json,sys,os
from fractions import Fraction as F
from functools import lru_cache
from scipy.linalg import eigh
from ival import I,PI,D,U,pos
from fastkernel import expneg,exp_scalar
from pilot_exact import mm,trans
def get(a):return I.rational(a)
def power(a,n):
 if n<0:return I(1)/power(a,-n)
 z=I(1)
 for _ in range(n):z=z*a
 return z
def factorial(n):return math.factorial(n)
def moment2(n):
 return F(factorial(2*n),4**n*factorial(n))
def boys_scalar(x,m):
 x=np.maximum(x,0);s=np.zeros_like(x);mask=x<=32;z=x[mask]
 term=np.ones_like(z);w=1/(2*m+1);acc=term*w
 for j in range(1,111):
  term=term*z/j;w*=2*j/(2*m+2*j+1);acc+=term*w
 s[mask]=acc*exp_scalar(z)
 z=x[~mask]
 if len(z):
  v=np.sqrt(np.pi)/(2*np.sqrt(z))
  for j in range(1,m+1):v*= (2*j-1)/(2*z)
  s[~mask]=v
 return s
def boys(x,m):
 x=pos(x);assert m<=20
 lo=boys_scalar(x.h,m);hi=boys_scalar(x.l,m)
 # positive series at x<=32 omitted raw tail <=32^111/111!/(1−32/112)<1e-13.
 # large-x asymptotic tail integral ∫_1∞ h^{2m} exp(−x h²)dh:
 # at x>=32 e^-x<2^-32, I_m <= e^-x/(2x)+(2m−1)I_{m−1}/(2x).
 tail=F(1,64*2**32)
 for j in range(1,m+1):tail=F(1,64*2**32)+F(2*j-1,64)*tail
 ab=float(tail+F(1,10**12))
 return I(np.maximum(0,D(lo*(1-2e-9)-ab)),U(hi*(1+2e-9)+ab))
if os.environ.get("ALT")=="1":
 from boys_alt import boys
 from ival import expneg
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
 lo=np.zeros((len(block),len(columns)));hi=lo.copy()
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
def spectral_levels(A,S):
 vals,X=eigh(A.mid(),S.mid());X=I(X)
 B=mm(mm(trans(X),A),X);M=mm(mm(trans(X),S),X)
 def err(R):
  return float(U(np.max(np.sum(np.maximum(abs(R.l),abs(R.h)),axis=1))*(1+4*len(vals)*np.finfo(float).eps)))
 es=err(M-I(np.eye(len(vals))));eb=err(B-I(np.diag(vals)))
 assert es<.1,(len(vals),es,eb)
 v=I(vals)-I(eb);den=I(D(np.where(v.l<0,1-es,1+es)),U(np.where(v.l<0,1-es,1+es)));out=(v/den).l
 return out,dict(es=es,eb=eb,lowest=float(vals[0]),dim=len(vals))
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
 # Optimize each component's Gaussian reference separately for the constant.
 components=[]
 for ix,lam in enumerate(mus):
  if lam==0:continue
  for q in [F(4,5),F(9,10),F(19,20),F(1),F(21,20),F(11,10),F(6,5)]:
   cc=[]
   for factor in [F(1),F(11,10),F(6,5),F(5,4),F(13,10),F(7,5),F(3,2),F(2)]:
    mu=lam*factor;l2=1/(2/get(lam).sq()-1/get(mu).sq()).sqrt()
    C=-(N*get(mu)+N*get(q*q)*l2)/PI.sqrt()
    for k in range(1,N):
     d=R*k;C+=(N-k)*(1/d-get(q*q)*(2*l2/PI.sqrt())*boys((l2*d).sq(),0))
    cc.append((float(C.l),mu,C))
   _,mu,C=max(cc,key=lambda x:x[0]);components.append(dict(ix=ix,lam=lam,mu=mu,q=q,C=C))
 assert F(0) in mus
 full_index=mus.index(F(0));mats=[]
 for m,block in blocks.items():
  bs=len(block);dim=N*bs
  sl=np.zeros((dim,dim));sh=sl.copy();tl=sl.copy();th=sl.copy();vl=np.zeros((len(mus),dim,dim));vh=vl.copy()
  for i in range(dim):
   atom1,k1=divmod(i,bs);a1,p1,j1=block[k1]
   for j in range(i,dim):
    atom2,k2=divmod(j,bs);a2,p2,j2=block[k2];d=atom2-atom1
    S,T=st(a1,p1,j1,a2,p2,j2,d,m);V=vac(a1,p1,j1,a2,p2,j2,d)[:,N-1-atom1:2*N-1-atom1].sum(1)
    sl[i,j]=sl[j,i]=S.l;sh[i,j]=sh[j,i]=S.h;tl[i,j]=tl[j,i]=T.l;th[i,j]=th[j,i]=T.h;vl[:,i,j]=vl[:,j,i]=V.l;vh[:,i,j]=vh[:,j,i]=V.h
  S=I(sl,sh);T=I(tl,th);C=contraction(name,m,block,N);S=mm(mm(trans(C),S),C);Sn=normalize(S,S)
  cAs=[]
  for comp in components:
   i,q=comp['ix'],comp['q'];Raw=T-get(q)*I(vl[i],vh[i])-get(1-q)*I(vl[full_index],vh[full_index])
   cAs.append(normalize(mm(mm(trans(C),Raw),C),S))
  mats.append((m,Sn,cAs));print('assembled',m,len(cAs),flush=True)
 # Optimize in floating point first; chosen parameters' interval checks are
 # independent of the screening estimate and cannot certify a bad candidate.
 def screen(pair):
  i,j,w=pair;z=float(w);v=[]
  for m,S,A in mats:
   H=z*A[i].mid()+(1-z)*A[j].mid()
   v.extend(np.repeat(eigh(H,S.mid(),eigvals_only=True),1 if m==0 else 2))
  return (z*components[i]['C'].mid()+(1-z)*components[j]['C'].mid()+2*sum(sorted(v)[:N//2]))/N
 singles=[(i,i,F(1)) for i in range(len(components))]
 rank=sorted([(float(screen(x)),x) for x in singles],reverse=True)
 print('screen best single',rank[:4],flush=True)
 top=[p[0] for _,p in rank[:min(24,len(rank))]]
 pairs=[(i,j,w) for x,i in enumerate(top) for j in top[x+1:] for w in [F(1,4),F(1,2),F(3,4)]]
 rank2=sorted([(float(screen(x)),x) for x in pairs],reverse=True)
 print('screen best mix',rank2[:4],flush=True)
 rows=[]
 for _,pair in rank[:3]+rank2[:6]:
  i,j,w=pair;v=[];checks=[]
  try:
   for m,S,A in mats:
    H=get(w)*A[i]+get(1-w)*A[j];ev,c=spectral_levels(H,S);checks.append(dict(m=m,**c));v.extend(np.repeat(ev,1 if m==0 else 2))
  except (AssertionError,np.linalg.LinAlgError,ValueError) as e:
   print('FAIL',pair,e,flush=True);continue
  floor=(get(w)*components[i]['C']+get(1-w)*components[j]['C']+2*I(np.array(sorted(v)[:N//2])).sum())/N
  p=lambda c:{k:str(c[k]) for k in ['mu','lam','q']}
  row=dict(N=N,R=str(RR),basis=name,weight=str(w),first=p(components[i]),second=p(components[j]),lower=float(floor.l),checks=checks)
  rows.append(row);print(row,flush=True)
 return rows
if __name__=='__main__':
 name=sys.argv[1];N=int(sys.argv[2]);R=sys.argv[3];mus=sys.argv[4:] or ['0','1/5','1/3','1/2','3/4','1']
 r=run(N,R,name,mus);json.dump(r,open(f'mixture_{name}_{N}_{R}'+('_alt' if os.environ.get('ALT')=='1' else '')+'.json','w'),indent=2)
