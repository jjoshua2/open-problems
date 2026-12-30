"""Independent exact integer/radical evaluation of original extension of detochenko #346726 dual method.
Uses that submission's transparent operator enumeration, not its floating certificate evaluator.
All dual arithmetic exact after choosing explicit dyadic multipliers.
"""
import sys
from pathlib import Path
sys.path.insert(0,'/workspace/scratch/11ceae138d77/p36_u6_ext36_ext52_author/lts_hubbard_comp346726')
sys.path.insert(0,'/workspace/scratch/11ceae138d77/p36_u6_ext36_ext52_author/ctrl')
import run as orig
import numpy as np, math, time, json, resource
from fractions import Fraction as F
from pathlib import Path
Q=1<<44;Z=1<<50;GQ=1<<38;DGRAM=GQ*GQ

def phase_data(L):
 if L==4:
  ca=[1,0,-1,0];cb=[0]*4;sa=[0,1,0,-1];sb=[0]*4;P=1;r=0
 elif L==6:
  ca=[2,1,-1,-2,-1,1];cb=[0]*6;sa=[0]*6;sb=[0,1,1,0,-1,-1];P=2;r=math.isqrt(3*Z*Z);assert r*r<=3*Z*Z<(r+1)**2
 elif L==8:
  ca=[1,0,0,0,-1,0,0,0];cb=[0,1,0,-1,0,-1,0,1];sa=[0,0,1,0,0,0,-1,0];sb=[0,1,0,1,0,-1,0,-1];P=1;r=math.isqrt(Z*Z//2);assert 2*r*r<=Z*Z<2*(r+1)**2
 else:raise ValueError(L)
 return (*map(lambda x:np.array(x,dtype=np.int64),(ca,cb,sa,sb)),P,r)

def operator_extra(L,variant='ext12'):
 variant=variant.removesuffix('_ph')
 radius=2 if L==4 else 5
 far=[(x,y) for x in range(-2,3) for y in range(-2,3) if 2<=x*x+y*y<=radius]
 extra=[p for d in far for p in ((d,d),((0,0),d),(d,(0,0)))]
 nb=[(1,0),(-1,0),(0,1),(0,-1)]
 if variant in ('ext12','ext28','ext36','ext52'):extra += [(a,b) for a,b in orig.itertools.permutations(nb,2)]
 if variant in ('ext28','ext36','ext52'):
  diag=[(x,y) for x in (-1,1) for y in (-1,1)]
  bonds=[(a,b) for a in nb for b in diag if abs(a[0]-b[0])+abs(a[1]-b[1])==1]
  extra += bonds+[(b,a) for a,b in bonds]
 if variant in ('ext36','ext52'):
  axial=[(a,(2*a[0],2*a[1])) for a in nb]
  extra+=axial+[(b,a) for a,b in axial]
 if variant=='ext52':
  assert L==6
  right=[(a,(2*b[0],2*b[1])) for a in nb for b in nb if a[0]*b[0]+a[1]*b[1]==0]
  assert len(right)==8
  extra+=right+[(b,a) for a,b in right]
 assert len(extra)==len(set(extra))
 return extra

def maxabs(a):return int(np.max(np.abs(a),initial=0))
def as_int(a):
 a=np.asarray(a);assert np.all(np.isfinite(a)) and np.all(a==np.rint(a)) and maxabs(a)<2**53
 return a.astype(np.int64)
def quant(a):return as_int(np.rint(a*Q))
def mul_checked(a,b):
 assert maxabs(a)*maxabs(b)<2**63
 return a*b
def bin_int(idx,val,n):
 i=np.ravel(idx);v=np.ravel(val);assert len(i)==len(v) and np.min(i,initial=0)>=0 and np.max(i,initial=0)<n
 count=np.bincount(i,minlength=n);assert maxabs(v)*maxabs(count)<2**63
 out=np.zeros(n,dtype=np.int64);np.add.at(out,i,v);return out
def mat_int(a,b):
 assert a.shape[-1]==b.shape[-2] and maxabs(a)*maxabs(b)*a.shape[-1]<2**63
 return a@b
def dot_py(a,b):return sum(int(x)*int(y) for x,y in zip(np.ravel(a),np.ravel(b)))
def sum_py(a):return sum(map(int,np.ravel(a)))
def to_obj(a):return a.astype(object)

def rational_inverse(A):
 n=len(A);B=[[F(t) for t in row]+[F(i==j) for j in range(n)] for i,row in enumerate(A)]
 for j in range(n):
  p=next(k for k in range(j,n) if B[k][j])
  B[j],B[p]=B[p],B[j]
  a=B[j][j];B[j]=[x/a for x in B[j]]
  for k in range(n):
   if k==j:continue
   a=B[k][j]
   B[k]=[x-a*y for x,y in zip(B[k],B[j])]
 return [row[n:] for row in B]
def rational_pinv(G,P):
 n=len(P)
 if n!=6:return rational_inverse(G)
 # n=3 spin-1/2 permutation Gram has only antisymmetric null direction.
 v=[(-1)**(3-orig.cycles(p)) for p in P]
 assert all(sum(a*b for a,b in zip(row,v))==0 for row in G)
 Pr=[[F(a*b,6) for b in v] for a in v]
 A=[[F(x)+y for x,y in zip(row,p)] for row,p in zip(G,Pr)]
 W=rational_inverse(A)
 return [[x-y for x,y in zip(row,p)] for row,p in zip(W,Pr)]
def exact_relaxation(L,U,N,variant):
 # Multiply every spin-function coefficient by their common exact denominator 24.
 # Original spin_tables checked the rational G W G identity. Recover its small rational values exactly.
 tab={}
 for n in (1,2,3):
  P=list(orig.itertools.permutations(range(n)));mul=lambda p,q:tuple(p[i] for i in q);inv=lambda p:tuple(sorted(range(n),key=lambda i:p[i]))
  G=[[2**orig.cycles(mul(inv(p),q)) for q in P] for p in P];W=rational_pinv(G,P);Rng=range(len(P))
  GW=[[sum(G[i][k]*W[k][j] for k in Rng) for j in Rng] for i in Rng]
  assert all(sum(GW[i][k]*G[k][j] for k in Rng)==G[i][j] for i in Rng for j in Rng)
  for sc in orig.itertools.product((0,1),repeat=n):
   for sa in orig.itertools.product((0,1),repeat=n):
    d=[all(sa[p[k]]==sc[k] for k in range(n)) for p in P];coef=[(-1)**(n-orig.cycles(p))*sum(W[i][j] for j in Rng if d[j])*24 for i,p in enumerate(P)]
    assert all(v.denominator==1 for v in coef);tab[sc,sa]=[(list(p),int(v)) for p,v in zip(P,coef) if v]
    assert tab[sc,sa]==[(p,int(F(v).limit_denominator(24)*24)) for p,v in orig.Linear.tables[sc,sa]]
 orig.Linear.tables=tab
 string=orig.Linear.string
 def scaled_string(self,row,coef,st,sites):
  j=len(self.t);string(self,row,coef,st,sites)
  for k in range(j,len(self.t)):
   r,c,code,n=self.t[k];c=as_int(c)*(24 if n==0 else 1);self.t[k]=(r,c,code,n)
   assert maxabs(c)*len(c)<2**50
 orig.Linear.string=scaled_string
 # local operators' coefficients and U are integers. Every float bincount/add-at in constructor
 # combines only integer-scaled coeffs. Bound total absolute terms for each operator family.
 oldmoment=orig.moment
 def checked_moment(*a,**kw):
  out=oldmoment(*a,**kw)
  assert sum(maxabs(t[1])*len(t[1]) for t in out.t)<2**53
  return out
 orig.moment=checked_moment
 extra=operator_extra(L,variant)
 R=orig.Relaxation(L,float(U),N,extra)
 if variant.endswith('_ph'):
  import phsym;R=phsym.extend(R)
 print('dimensions',R.mx,R.nz,len(R.f),R.no,flush=True)
 # Constructor's equation-of-motion integer sums are also exact (<125 rows * 4 operators * 5 terms * max spin coefficient).
 for b in R.B:as_int(b[1]);as_int(b[4])
 as_int(R.Ez[2]);as_int(R.f)
 return R

def project_psd_bound(xr,xi):
 # Explicit dyadic Gram factor, chosen numerically but checked by exact residual.
 a=(xr.astype(float)+1j*xi.astype(float))/Q
 if not np.any(xi):a=a.real
 assert np.array_equal(xr,xr.T) and np.array_equal(xi,-xi.T)
 w,V=np.linalg.eigh(a);B=V*np.sqrt(np.maximum(w,0))[None,:]
 R=as_int(np.rint(B.real*GQ));I=as_int(np.rint(B.imag*GQ))
 # Exact dot product bounds (Cauchy-Schwarz of integer rows); all partial sums fit.
 norms=[sum(int(x)**2+int(y)**2 for x,y in zip(r,i)) for r,i in zip(R,I)];assert max(norms)<2**100
 R=R.astype(object);I=I.astype(object)
 GR=R@R.T+I@I.T;GI=I@R.T-R@I.T
 # Independent spot exact diagonal, and exact Hermiticity on all entries.
 assert np.array_equal(GR,GR.T) and np.array_equal(GI,-GI.T)
 assert all(int(GR[k,k])==norms[k] and int(GI[k,k])==0 for k in range(len(norms)))
 fac=DGRAM//Q;assert DGRAM%Q==0
 d2=0
 for x,y,p,q in zip(xr.flat,xi.flat,GR.flat,GI.flat):
  d2+=(int(x)*fac-int(p))**2+(int(y)*fac-int(q))**2
 d=math.isqrt(d2);d+=d*d<d2
 assert d*d>=d2 and (d==0 or (d-1)*(d-1)<d2)
 return F(d,DGRAM)

def lower_eval(R,witness,L,U,N,output):
 CA,CB,SA,SB,Pden,SQ=phase_data(L)
 X=quant(witness['X']);FR=[quant(witness[f'F{i}'].real) for i in range(4)];FI=[quant(witness[f'F{i}'].imag) for i in range(4)];mu=quant(witness['mu']);lat=R.lat;V=lat.V;m=lat.m;nn=lat.nn;D=V*V*Pden;wt=as_int(lat.wt)
 assert X.shape==(4*nn,V,V) and np.array_equal(X,np.swapaxes(X,1,2))
 assert all(a.shape==(nn,no,no) for a,no in zip(FR,R.no))
 a=lat.a;ph=(lat.x[:,None]*lat.x+lat.y[:,None]*lat.y)%L;pha=CA[ph[lat.reps]];phb=CB[ph[lat.reps]];spha=SA[ph[lat.reps]];sphb=SB[ph[lat.reps]]
 # Global momentum P,Q,G and energy coefficients, integers / D.
 P,Qm,S,T=[mul_checked(v,wt[:,None,None]) for v in X.reshape(4,nn,V,V)]
 aw=to_obj(bin_int(lat.P,P+Qm,m))+to_obj(bin_int(lat.Gd,2*S,m))-to_obj(bin_int(lat.Gx,S+T,m))
 qd=Qm[:,a,a];gd=(S+T)[:,a,a]
 an=-to_obj(bin_int(lat.d1,qd,nn))-to_obj(bin_int(lat.d2,qd,nn))+to_obj(bin_int(lat.dg,gd,nn))
 adj=np.concatenate([aw,an]);ea=np.r_[U*Pden*as_int(lat.cnt),-4*V*bin_int(lat.nidx,CA[lat.x]+CA[lat.y],nn)]
 eb=np.r_[np.zeros(m,np.int64),-4*V*bin_int(lat.nidx,CB[lat.x]+CB[lat.y],nn)]
 rxA=to_obj(ea)*Q-adj*D;rxB=to_obj(eb)*Q
 # Rebuild equality coefficients exactly in Q(sqrt(2)/2). Fourier exponents are integer residues mod 8.
 idx=lat.idx.ravel();K,k,kp=(v.ravel() for v in np.meshgrid(a,a,a,indexing='ij'));Kk=lat.sub[K,k];Kp=lat.sub[K,kp]
 row=0
 for j,k0 in enumerate(lat.reps):
  xa=2*bin_int(lat.idx[lat.add[k0],k0,k0],np.ones(V,np.int64),R.mx)-bin_int(lat.idx[lat.add[k0],k0,a],np.ones(V,np.int64),R.mx);xa[m+j]=-(N-1)
  rxA+=to_obj(xa)*(int(mu[row])*D);row+=1
 rxA[m:]+=to_obj(2*wt)*(int(mu[row])*D);row+=1
 for c in R.codes[1][0]:
  rxA[m:]+=to_obj(bin_int(lat.nidx,CA[ph[:,c]],nn))*(int(mu[row])*2*V)
  rxB[m:]+=to_obj(bin_int(lat.nidx,CB[ph[:,c]],nn))*(int(mu[row])*2*V);row+=1
 for c in R.codes[2][0]:
  j1,i2,j2=c//(V*V),c%(V*V)//V,c%V
  v1=(-ph[Kk,i2]+ph[Kp,j2]+ph[kp,j1])%L;v2=(-ph[Kk,i2]+ph[Kp,j1]+ph[kp,j2])%L
  rxA[:m]+=to_obj(bin_int(idx,2*CA[v1]-CA[v2],m))*(2*int(mu[row]))
  rxB[:m]+=to_obj(bin_int(idx,2*CB[v1]-CB[v2],m))*(2*int(mu[row]));row+=1
 if hasattr(R,'ph'):
  for xa,rhs in R.ph:rxA+=to_obj(xa)*(int(mu[row])*D);row+=1
 assert row==R.nx
 # Constant term, scaled Q*24. R.f before link equations is unscaled; EOM is already *24.
 f=as_int(R.f);f[:R.nx]*=24
 mainA=Pden*(-24*sum_py(Qm[:,a,a])-dot_py(mu,f));mainB=0
 r,v,c=R.Ez;c=as_int(c);c[r<R.nx]*=24
 rzA=Pden*to_obj(bin_int(v,mul_checked(mu[r],c),R.nz));rzB=np.zeros(R.nz,dtype=object)
 for (nt,c0,r,v,co,rows),(i,j),q,fr,fi in zip(R.B,R.tr,R.mult,FR,FI):
  mlt=wt[:,None]*as_int(q)[None,:];yr=mul_checked(fr[:,i,j],mlt);yi=mul_checked(fi[:,i,j],mlt)
  for component,pa,ps in [(0,pha,spha),(1,phb,sphb)]:
   d=mat_int(yr.T,pa)+mat_int(yi.T,ps)
   merged=bin_int(rows,d.ravel(),len(c0));const=dot_py(as_int(c0),merged)
   adj=to_obj(bin_int(v,mul_checked(as_int(co),merged[r]),R.nz))
   if component==0:mainA-=const;rzA-=adj
   else:mainB-=const;rzB-=adj
 # Bound exact residual in radical field by enclosing t=sqrt(1/2) in [SQ/Z,(SQ+1)/Z].
 denomX=Q*D*Z;denomZ=Q*24*Pden*Z
 rx=[int(x)*Z+int(y)*SQ for x,y in zip(rxA,rxB)];resX=F(sum(abs(x)+abs(int(y)) for x,y in zip(rx,rxB)),denomX)
 rz=[int(x)*Z+int(y)*SQ for x,y in zip(rzA,rzB)];bz=np.concatenate([np.full(len(R.codes[n][0]),2**n) for n in (1,2,3)]).astype(np.int64)
 # Any exact multiple of Pauli relation is legal. Weighted median minimizes L1 residual on each class.
 outside=np.flatnonzero(R.cls<0);resZ=F(sum(int(bz[k])*abs(rz[k]) for k in outside))
 # Each class consists only of E3 variables; all have same bz=8.
 groups={}
 for k in np.flatnonzero(R.cls>=0):groups.setdefault(int(R.cls[k]),[]).append(int(k))
 for group in groups.values():
  assert all(bz[k]==8 for k in group)
  pairs=sorted((F(rz[k],int(R.cc[k])),int(R.cc[k])) for k in group);tot=sum(w for x,w in pairs);s=0
  for med,w in pairs:
   s+=w
   if 2*s>=tot:break
  resZ+=sum(8*abs(F(rz[k])-int(R.cc[k])*med) for k in group)
 resZ+=sum(int(bz[k])*abs(int(rzB[k])) for k in range(R.nz));resZ/=denomZ
 main=F(mainA*Z+mainB*SQ-abs(mainB),denomZ)
 # PSD losses by exact Frobenius residual bounds; trace bounds from spin-normalized P/Q/G and local operator norms.
 loss=F(0)
 for k,x in enumerate(X):
  delta=project_psd_bound(x,np.zeros_like(x));loss+=int(wt[k%nn])*[N//2,V-N//2,N,N//2][k//nn]*delta
 for fr,fi,o in zip(FR,FI,[R.norms[0],R.norms[0],R.norms[1],R.norms[1]]):
  delta=max(project_psd_bound(x,y) for x,y in zip(fr,fi));loss+=V*int(o)*delta
 lo=main-resX-resZ-loss
 print('main',float(main),'resX',float(resX),'resZ',float(resZ),'PSD loss',float(loss),'lower',float(lo),flush=True)
 out={'lower':str(lo),'decimal':str(F((lo*10**6).__floor__(),10**6)),'main':str(main),'resX':str(resX),'resZ':str(resZ),'psd_loss':str(loss),'Q':Q,'root_floor':SQ,'root_den':Z}
 Path(output).write_text(json.dumps(out,indent=2));return lo

if __name__=='__main__':
 import argparse
 ap=argparse.ArgumentParser();ap.add_argument('L',type=int);ap.add_argument('U',type=int);ap.add_argument('nf',type=int);ap.add_argument('variant');ap.add_argument('witness');ap.add_argument('output');a=ap.parse_args();t=time.time()
 model=exact_relaxation(a.L,a.U,2*a.nf,a.variant);print('exact enumeration built',time.time()-t,flush=True)
 w=np.load(a.witness,allow_pickle=False);lo=lower_eval(model,w,a.L,a.U,2*a.nf,a.output);print('seconds',time.time()-t,'RSS KiB',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)
