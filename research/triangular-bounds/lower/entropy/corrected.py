"""floor.py with a corrected rounding budget, for the 16 and 18 site certificates:
    OPENBLAS_NUM_THREADS=4 python corrected.py c18_J2_0.npz
The corrections are by the author of research/certified-triangular-entropy-corrected19 (commit e25a5df5958fa46eb14e343efef6d8fb30df284b, corrected.py; its
README states the argument for each one).  Changed here: the paths, the number of threads, a start for L from a file, 16 instead of 128 units of rounding per
exchange in the basis (at most 5 are needed, see Paths.apply), and exchange.so may be used (the same double-precision operations in the same order, compiled
without contraction)."""
import os
for v in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ.setdefault(v,'4')
import sys,math,json,numpy as np
from pathlib import Path
from fractions import Fraction as F
from decimal import Decimal,localcontext
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
import floor as w
u=w.u
def nf(x):
 a=np.asarray(x);z=float(np.linalg.norm(a))*(1+1e-7)+1e-140
 assert a.size<=100_000_000 and math.isfinite(z)
 return z
w.nf=nf
def exp_poly(x):
 x=np.asarray(x,dtype=np.float64);assert np.isfinite(x).all() and abs(x).max(initial=0.)<=128
 z=x/512.;p=np.full_like(z,1./math.factorial(16))
 for j in range(15,-1,-1):p=p*z+1./math.factorial(j)
 for _ in range(9):p=p*p
 return p
def sinhc_poly(d):
 d=np.asarray(d,dtype=np.float64);assert np.isfinite(d).all() and np.min(d,initial=0.)>=0 and np.max(d,initial=0.)<=64
 z=d*d;t=np.ones_like(d);p=t.copy()
 for k in range(1,129):t=t*z/((2*k)*(2*k+1));p+=t
 return p
def largest(Y):
 n=len(Y);t=float(np.linalg.eigvalsh(Y)[-1]);step=1e-9*abs(t)+1e-100;i=np.arange(n)
 while True:
  s=t+step;M=-Y.copy();M[i,i]+=s
  assert math.isfinite(s) and np.isfinite(M).all()
  try:F0=np.linalg.cholesky(M)
  except np.linalg.LinAlgError:step*=4;continue
  assert np.isfinite(F0).all()
  C=F0@F0.T;R=M-C
  e=nf(R)+w.gam(n+8)*nf(F0)**2*1.02+32*u*(nf(M)+nf(C)+abs(s)*math.sqrt(n)+nf(Y))+1e-140
  return s+e*(1+1e-7)+32*u*(abs(s)+e)+1e-9*nf(Y)

class Basis:
 """Untrusted numerical symmetry-basis proposal, corrected projector witnesses."""
 def __init__(s):
  N=len(w.SITES);R=s.R=w.paths(N);wr=w.moved(w.SITES,w.turn);wm=w.moved(w.SITES,w.mirror)
  assert tuple(w.turn(w.turn(w.turn(p))) for p in w.SITES)==tuple(w.SITES)
  assert tuple(w.mirror(w.mirror(p)) for p in w.SITES)==tuple(w.SITES)
  assert all(w.mirror(w.turn(w.mirror(p)))==w.turn(w.turn(p)) for p in w.SITES)
  s.blocks=[];rng=np.random.default_rng(0)
  cyc=lambda f:tuple(len(o) for o in {frozenset([p,f(p),f(f(p))]) for p in w.SITES})
  def fixed(cy,k):
   p=[1]+[0]*k
   for l in cy:p=[p[i]+(p[i-l] if i>=l else 0) for i in range(k+1)]
   return p[k]
  for S,n in R.dim.items():
   tot=0;k=(N-S)//2;a,b,c=(fixed(q,k)-(fixed(q,k-1) if k else 0) for q in ((1,)*N,cyc(w.turn),cyc(w.mirror)))
   assert (a+2*b+3*c)%6==0 and (a+2*b-3*c)%6==0 and (a-b)%3==0
   for kind,d in enumerate(((a+2*b+3*c)//6,(a+2*b-3*c)//6,(a-b)//3)):
    if not d:continue
    def P(V):
     x=R.apply(wr,S,V);y=R.apply(wr,S,x)
     A=(V+x+y)/3 if kind<2 else (2*V-x-y)/3
     z=R.apply(wm,S,A)
     return (A-z)/2 if kind==1 else (A+z)/2
    Y=w.loewdin(P(rng.normal(size=(n,d)).astype(w.f32)).astype(float));Y=w.loewdin(P(Y),2)
    Z=P(Y);d1=nf(Y-Z)+16*u*(2*len(wr)+len(wm)+4)*nf(Y)
    g,e=w.gram(Y)
    # Z_exact=P Y, so Y^TY-Z_exact^T Z_exact=(Y-Z_exact)^T(Y-Z_exact).
    eta=nf(g-np.eye(d))+e+32*u*nf(g)+d1*d1
    assert eta<1e-3
    # nearest isometry in range(P); using eta rather than eta/(1+sqrt(1-eta))
    L=[Y];E=[d1+eta]
    if kind==2:
     L.append((R.apply(wr,S,Y)+Y/2)*(2/math.sqrt(3)))
     E.append(1.8*d1+eta+16*u*(len(wr)+4)*nf(Y))
    s.blocks.append((S,len(L),d,L,E));tot+=len(L)*d
   assert tot==n
 def turned(s,R,dt=float):
  word=w.front(R)
  return ([[s.R.apply(word,S,x).astype(dt) for x in L] for S,g,d,L,E in s.blocks],
          [[e+32*len(word)*u*nf(x)*1.02 for e,x in zip(E,L)] for S,g,d,L,E in s.blocks])
w.Basis=Basis

def lift(bas,n,V,EV,X,out,err):
 cut=bas.R.cut(n);nx=max(nf(x) for x in X.values())
 for b,(S,g,d,_,_) in enumerate(bas.blocks):
  for v,ev in zip(V[b],EV[b]):
   assert ev<.01
   Y=np.empty_like(v)
   for q,l in cut[S]:np.matmul(X[q],v[l],out=Y[l])
   mat=v.T@Y/g
   err[b]+=(w.gam(len(v)+20)*nf(v)*(nf(Y)+1.02*nx)+2.1*ev*nx)/g+32*u*(nf(out[b])+nf(mat))
   out[b]+=mat
w.lift=lift

def exponent(bas,X,T):
 A=[np.zeros((d,d)) for S,g,d,_,_ in bas.blocks];err=[1e-13]*len(A)
 for (R,h),x,bo in zip(w.OVERLAPS,X,w.bonds()):
  rp=w.paths(len(R));kept=set(map(h,R))==set(R);Y={};Z={};e=0.
  for S,n in rp.dim.items():
   a=(x[S]+x[S].T)/2;H=np.zeros((n,n));I=np.eye(n);de=32*u*nf(a)/T
   for p,q,wt in bo:
    order=list(range(len(R)));i,j=R.index(p),R.index(q);order[i],order[j]=j,i
    H+=float(wt)*(.5*rp.apply(w.word(order),S,I)-.25*I)
   de+=1024*u*(len(bo)+1)*math.sqrt(n)/T
   if kept:
    word=w.moved(R,h);b=rp.apply(word,S,rp.apply(word,S,a).T)
    de+=(128*len(word)+32)*u*nf(a)/T;a=a-b
   Y[S]=-(a+H)/T;Y[S]=(Y[S]+Y[S].T)/2;Z[S]=x[S]/T;Z[S]=(Z[S]+Z[S].T)/2
   de+=32*u*(nf(a)+nf(H))/T+32*u*(nf(Y[S])+nf(Z[S]));e=max(e,de)
  for sites,op in [(R,Y)]+([] if kept else [([h(p) for p in R],Z)]):lift(bas,len(R),*bas.turned(sites),op,A,err)
  err=[z+(1 if kept else 2)*e for z in err]
 return A,err
w.exponent=exponent

def partial_trace(bas,E,top):
 R={q:np.zeros((n,n)) for q,n in w.paths(len(w.SITES)-1).dim.items()};ct=bas.R.cut(len(w.SITES)-1)
 es={};rounderr={q:0. for q in R}
 for (S,g,d,L,EU),(vals,V,o) in zip(bas.blocks,E):
  x=es.setdefault(S,[0.,0.]);assert abs(top)<1e6 and abs(vals).max()<1e6
  j=int(np.searchsorted(vals,top-36.));x[1]=max(x[1],1e-15 if j else 0.)
  if j==d:continue
  f=V[:,j:]*exp_poly((vals[j:]-top)/2);fr=nf(f)
  for U,eu in zip(L,EU):
   Y=np.zeros((len(U),d-j))
   for a in range(0,d,128):Y+=U[:,a:a+128]@f[a:a+128]
   # exact isometric U and polar eigvectors. exp_poly relative error
   # handled multiplicatively in final Loewner bound, not additive.
   e=(eu*(1+o)+o)*(1+2e-10)+16*u*fr+w.gam(140+d//128)*nf(U)*fr*1.02
   x[0]+=e*e
   for q,l in ct[S]:
    y=Y[l];weight=(S+1)/(q+1);z=weight*(y@y.T)
    rounderr[q]+=weight*w.gam(y.shape[1]+8)*nf(y)**2*1.02+16*u*(nf(R[q])+nf(z))
    R[q]+=z
 w.say('errors after the exponential: factors %.1e, cut %.1e, products %.1e'%(max(2.01*math.sqrt(x)+x for x,_ in es.values()),max(y for _,y in es.values()),max(rounderr.values())))
 # stack exact U_p Q block factors, operator norm <=1+2e-10; each S
 # stack Frobenius difference sqrt sum errors squared. Partial trace opnorm2.
 eps=2*max((2.01*math.sqrt(x)+x+y) for x,y in es.values())+max(rounderr.values())
 return {q:(x+x.T)/2 for q,x in R.items()},eps*1.02+128*u*max(nf(x) for x in R.values())

def certify(bas,A0,err0,T,vals,V,cut=1e-15):
 o={q:w.polar(V[q]) for q in V};assert max(o.values())<.01;L={};el=0.
 for q in V:
  Y=V[q]*vals[q];L[q]=Y@V[q].T;L[q]=(L[q]+L[q].T)/2
  el=max(el,w.gam(len(Y)+10)*nf(Y)*nf(V[q])*1.02+2.1*o[q]*float(abs(vals[q]).max())+32*u*nf(L[q]))
 A=[a.copy() for a in A0];err=[e+el for e in err0];lift(bas,len(w.SITES)-1,[L_ for *_,L_,_ in bas.blocks],[e for *_,e in bas.blocks],L,A,err);del L
 E=[];delta=0.
 for b,a in enumerate(A):
  x,W,e,oo=w.eigen((a+a.T)/2);assert oo<.01
  delta=max(delta,e+err[b]+32*u*nf(a));E.append((x,W,oo))
 delta=delta*1.02+1e-5
 top=max(float(x[-1]) for x,_,_ in E);R,eps=partial_trace(bas,E,top);del E
 lam=0.;tops={}
 for q,r in R.items():
  l=vals[q];n=len(l);assert abs(l).max()<=64
  x=V[q].T@(r@V[q]);e=(eps+2.1*o[q]*nf(r)+2.2*w.gam(n+8)*nf(V[q])*nf(r))*1.02
  y=np.empty_like(x)
  for a in range(0,n,64):
   d=abs(l[a:a+64,None]-l[None,:])/2
   y[a:a+64]=x[a:a+64]*exp_poly(-(l[a:a+64,None]+l[None,:])/2)/sinhc_poly(d)
  y=(y+y.T)/2;y[np.diag_indices(n)]+=e*exp_poly(-l)*(1+1e-9)+1e-9*nf(y)
  la=largest(y);tops[q]=(round(math.log(la)+top,5),float('%.1e'%(e*math.exp(-l.min()))));lam=max(lam,la)
 assert lam>0 and math.isfinite(lam)
 with localcontext() as c:
  c.prec=80
  a=Decimal.from_float(lam).ln()+Decimal.from_float(top)+Decimal.from_float(delta)+Decimal('2e-10')+Decimal('1e-65')
  v=-Decimal.from_float(T)*a-Decimal('1e-60')
 w.say('corrected floor',float(v),'delta',delta,'eps',eps,'per spin: largest eigenvalue, allowance for rounding',tops)
 return F(v)
w.certify=certify

def polish(bas,A0,L,single,double,clip=1e-6):
 """Heavy-ball rounds for L from a stored start (18 sites: the basis stays in double precision once, to save memory).  Nothing here is trusted."""
 n=len(w.SITES)-1;f32=w.f32;last=L
 class Lazy:
  def __init__(s,x):s.x=x
  def __iter__(s):return (y.astype(f32) for y in s.x)
 class One:pass
 for k in range(single+double):
  dbl=k>=single
  if k==single:L={q:(x+x.T).astype(float)/2 for q,x in L.items()};last=L
  A=[x.copy() if dbl else x.astype(f32) for x in A0]
  if dbl:lift(bas,n,[U for *_,U,_ in bas.blocks],[e for *_,e in bas.blocks],L,A,[0.]*len(A))
  else:
   for b,(S,g,d,U,_) in enumerate(bas.blocks):
    o=One();o.R=bas.R;o.blocks=[(S,g,d,0,0)]
    for x in U:w.lift32(o,n,[[x.astype(f32)]],L,[A[b]])
  ev,z=w.density(bas,A,[U if dbl else Lazy(U) for *_,U,_ in bas.blocks],1e-13 if dbl else 1e-9);del A;ln=w.log_of(ev,clip if dbl else 1e-6);new={};dt=float if dbl else f32
  s,m=(1.5 if k==single>0 else 1.,0.) if dbl else (1.3,0.) if k==0 else (2.9,.5)
  for q in list(ev):V=ev.pop(q)[1];new[q]=L[q]+dt(s)*((V*ln[q].astype(dt))@V.T-L[q])+(dt(m)*(L[q]-last[q]) if m else 0)
  L,last=new,(None if dbl else L);w.say('round',k+1,'double' if dbl else 'single','value %.6f'%(-w.TEMP*z))
  if dbl:L={q:(x+x.T)/2 for q,x in L.items()}
 ev={}
 for q in list(L):ev[q]=np.linalg.eigh(L.pop(q))
 return {q:x for q,(x,_) in ev.items()},{q:V for q,(_,V) in ev.items()}
def main(name,start=None,single=0,double=1,clip=1e-6,out=None):
 """out: writes the final L in double precision; start=that file single=0 double=0 then checks it without changing it.
 start: optional file with a first L (upper triangles per spin); without it L is found from zero (18 sites: about an hour on 4 cores)."""
 w.TEMP,J2,X=w.load(name);assert w.geometry_ok()
 good=[n for n in (36,48,64,100,108,144,196,256,300,324,400,576,768,900,1200,1728,1764) if w.fits(n)];print('J2 =',J2,': the argument holds for the infinite lattice and the periodic cells with',good,'sites',flush=True)
 bas=Basis();w.say('basis, error',max(max(e) for *_,e in bas.blocks));A0,err=exponent(bas,X,w.TEMP);w.say('operator K')
 if start:
  z=np.load(start);L={}
  for q,n in w.paths(len(w.SITES)-1).dim.items():x=np.zeros((n,n),float if z[str(q)].dtype==float else w.f32);x[np.triu_indices(n)]=z[str(q)];L[q]=x+x.T-np.diag(np.diag(x))
  vals,V=polish(bas,A0,L,single,double,clip)
 else:vals,V=w.shield(bas,A0) if len(w.SITES)<18 else w.shield(bas,A0,(4,),20,((1.3,0.),(1.,0.),(1.,0.)),clip=clip)
 if out:np.savez(out,**{str(q):((V[q]*vals[q])@V[q].T)[np.triu_indices(len(V[q]))].astype(float) for q in V})
 v=F(math.floor(certify(bas,A0,err,w.TEMP,vals,V)*10**7),10**7);print('PROVED: energy per site >=',v,'=',float(v))
if __name__=='__main__':a=dict(x.split('=') for x in sys.argv[2:]);main(sys.argv[1],a.get('start'),int(a.get('single',0)),int(a.get('double',1)),float(a.get('clip',1e-6)),a.get('out'))
