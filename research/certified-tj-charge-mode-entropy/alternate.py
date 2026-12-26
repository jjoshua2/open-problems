import json,os,runpy,hashlib,math
from pathlib import Path
from fractions import Fraction as F
from itertools import product
from collections import Counter
from functools import lru_cache
# Inherit independently reconstructed prior full count operators/anchors, cold replay exact.
here=Path.cwd();os.chdir('../qmbl_tj_charge_audit');prior=runpy.run_path('alternate.py');os.chdir(here)
base=json.load(open('base.json'));new=json.load(open('rows.json'));bias=json.load(open('bias_proposals.json'))
assert hashlib.sha256(json.dumps(base,sort_keys=True,separators=(',',':')).encode()).hexdigest()=='afdbc91606a04c8ef76136e9fd5afe0f3dbccee8b48347d3bc102ba108cf14a7'
cfg,rings,U,Ut,J,w,chars,label=[prior[k]for k in ['cfg','rings','U','Ut','J','w','chars','label']]
I,ilog,entropy,B=[prior[k]for k in ['I','ilog','entropy','B']]
baseF={(r['h'],r['mode'],r['T']):r for r in base['finite']};baseT={(r['h'],r['mode'],r['T']):r for r in base['tdl']}
G=10**45
def log_unit(t):
 assert 1<=t<=2
 x=(t-1)/(t+1);xl=math.floor(x*G);xu=math.ceil(x*G);l2=xl*xl//G;u2=-(-xu*xu//G);tl,tu=xl,xu
 sl,su=tl,tu
 for k in range(1,65):
  tl=tl*l2//G;tu=-(-tu*u2//G)
  sl+=tl//(2*k+1);su+=-(-tu//(2*k+1))
 rem=F(tu,G)*F(u2,G)/131/(1-F(u2,G))
 return F(2*sl,G),F(2*su,G)+2*rem
L2=log_unit(F(2))
def ilog(t):
 t=F(t);k=0
 assert t>0
 while t<1:t*=2;k-=1
 while t>2:t/=2;k+=1
 l,u=log_unit(t);a,b=sorted(k*x for x in L2)
 return l+a,u+b
def dn(x):return F(math.floor(x*G),G)
def up(x):return F(math.ceil(x*G),G)
@lru_cache(None)
def em(t):
 # exp(-t) nonnegative with exact rational Taylor + geometric remainder.
 assert t>=0
 if t>=160:
  assert F(1,2**160)<F(1,G);return F(0),F(1,G)
 m=0;x=t
 while x>F(1,4):x/=2;m+=1
 # exact decimal-grid positive Taylor interval at reduced x.
 xl=math.floor(x*G);xu=math.ceil(x*G);tl=tu=G;sl=su=G
 for j in range(1,33):
  tl=tl*xl//(G*j);tu=-(-tu*xu//(G*j));sl+=tl;su+=tu
 rem=F(tu,G)*F(xu,G)/33/(1-F(xu,G)/34)
 l,u=dn(1/(F(su,G)+rem)),up(1/F(sl,G))
 for _ in range(m):l,u=dn(l*l),up(u*u)
 return l,u
def logsum(terms):
 l=u=F(0)
 for c,t in terms:
  a,b=em(t);l+=c*a;u+=c*b
 assert l>0
 return ilog(l)[0],ilog(u)[1]
# Reconstruct all rank and un-tilted b_v independently by prior literal character group graph.
counts={}
for r in w['mode']:
 h,m=r['h'],r['mode'];links,k,ncol=cfg[m];j=J[h];lam=F(r['lam']);norm=(3 if m=='joint'else 1)*h*h;V=sorted(v for v in product(range(h+1),repeat=k)if sum(v)==h);W=dict(zip(V,r['w']))
 Dr={}
 if ncol:
  for z in product(range(9),repeat=ncol):
   n=sum(z);e=sum(rings[h][a]for a in z);Dr[n]=min(Dr.get(n,e),e)
 reps={a:next(p for p in product(range(8),repeat=2)if label(m,p)==a)for a in range(k)}
 c=[chars(m,reps[a])for a in range(k)];rows=[];mom=Counter();sp=math.comb(64-h,(64-h)//2)
 for v,wv in W.items():
  M=sum(sum(v[i]*c[i][a]for i in range(k))**2 for a in range(len(c[0])));Q=F(M,norm);assert 0<=Q<=1
  rank=sp*math.prod(math.comb(64//k,x)for x in v);assert rank>0
  b=-j*(320-9*h)/4+(sum(Dr[x]for x in v)if ncol else 0)
  for (a,d),z in links.items():
   def rt(a,d):
    if v[a]==0:return F(0)
    u=list(v);u[a]-=1;u[d]+=1;return F(W[tuple(u)],wv)
   x,y=rt(a,d),rt(d,a)
   b-=z*(v[a]*x+v[d]*y);b+=z*min(v[a],v[d])*min(F(0),x+y-j/2)
  rows.append((b,Q,rank));mom[Q]+=rank
 assert sum(mom.values())==math.comb(64,h)*sp and max(mom)==1
 old=baseF[h,m,'0'];assert min(b-lam*norm*q for b,q,d in rows)==F(old['floor'])
 counts[h,m]=(rows,mom,lam*norm)
print('all 1738 independently rebuilt count energies/characters and eight exact hypergeometric rank sums PASS',flush=True)
@lru_cache(None)
def lZ(h,m,a):
 _,mom,_=counts[h,m]
 l,u=logsum((v,a*(1-q))for q,v in mom.items());return l+a,u+a
def ceil12(x):return F(math.ceil(x*10**12),10**12)
def chk_interval(l,u,claim,cap=None):
 a,b=ceil12(l),ceil12(u)
 if cap is not None:a,b=min(a,cap),min(b,cap)
 assert a==b==claim,(a,b,claim)
fwin=fresc=jwin=0;maxgain=F(0);bmap={(r['h'],r['mode'],r['T']):F(r['eta'])for r in bias}
for r in new['finite']:
 h,m,t=r['h'],r['mode'],r['T'];T=F(t);old=baseF[h,m,t];assert F(old['normalized_upper'])==F(r['old'])
 if not T:assert r['new']==r['old']and not r['strict'];continue
 rr,mom,eta0=counts[h,m];ell=F(old['floor']);A=F(r['alpha']);assert A>=0 and A<=80 and (2*A).denominator==1
 # Independent exact selected α, including nonwin. Compare min with exact prior ceiling.
 lz,uz=lZ(h,m,A);l,u=(U[h]-ell+T*lz)/(eta0+T*A),(U[h]-ell+T*uz)/(eta0+T*A)
 sep=F(r['separate_entropy_upper']);chk_interval(l,u,sep,F(r['old']))
 # Joint log partition factorized by exact minimum b_v−eta Q_v, all ranks.
 eta=bmap[h,m,t];assert eta>0 and eta==F(r['joint_bias']);g=min(b-eta*q for b,q,v in rr)
 lz,uz=logsum((v,(b-eta*q-g)/T)for b,q,v in rr)
 l,u=(U[h]-g+T*lz)/eta,(U[h]-g+T*uz)/eta
 joint=F(r['joint_boltzmann_upper']);chk_interval(l,u,joint,F(1))
 final=min(joint,sep);assert final==F(r['new']) and (final<F(r['old']))==r['strict']
 fwin+=r['strict'];fresc+=r['rescued'];jwin+=final<sep;maxgain=max(maxgain,sep-final)
 assert r['joint_material_gain']==(sep-final>=F(1,10000))
assert (fwin,fresc,jwin)==(28,0,27)and maxgain<F(685,10**9)
print('all56 finite positive-T selected relative entropy and joint Boltzmann directed endpoints PASS; 28 gains,0 rescues,27 submicro extras max',float(maxgain),flush=True)
def Hbpt(p):
 p=F(p)
 if p in(0,1):return I(0)
 assert 0<p<1
 l,u=ilog(p);a,b=ilog(1-p)
 return I(-p*u-(1-p)*b,-p*l-(1-p)*a)
def Hb(p):
 p=I(p);L=max(p.l,F(0));U=min(p.u,F(1))
 minv=min(Hbpt(L).l,Hbpt(U).l)
 at=F(1,2)if L<=F(1,2)<=U else L if L>F(1,2)else U
 return I(minv,Hbpt(at).u)
ln2=I(*ilog(2))
def ent(h,m,Q):
 rho=F(h,64);k=2 if m in ['checker','stripe']else 4
 s=Hbpt(rho)+(1-rho)*ln2
 strong=F(4)if k*rho>=F(1,2)else 1/(k*rho*(1-k*rho))
 c=strong*rho*rho*(F(1,2)if k==2 else F(3,2)if m=='joint'else 1)
 sd=s-c*Q
 if k==2:
  x=I(Q).sqrt()
  se=(Hb(rho*(1+x))+Hb(rho*(1-x)))/2+(1-rho)*ln2
 else:
  a=(1+3*Q)/4 if m=='joint'else max(Q,F(1,4))
  se=(Hbpt(4*rho*a)+3*Hbpt(4*rho*(1-a)/3))/4+(1-rho)*ln2
 return I(min(s.l,sd.l,se.l),min(s.u,sd.u,se.u))
tw=tr=0
for r in new['tdl']:
 h,m,t=r['h'],r['mode'],r['T'];T=F(t);old=F(baseT[h,m,t]['normalized_upper']);q=F(r['new']);assert F(r['old'])==old and q<=old
 es=ent(h,m,q);assert F(r['entropy_at_new'])>=es.u
 if not T:assert q==old;continue
 if q<old:
  assert B(h,m,q).l>Ut[h]+T*es.u and q>0
  prev=q-F(1,10**9);assert B(h,m,prev).u<=Ut[h]+T*ent(h,m,prev).l
 elif q==1:assert B(h,m,q).u<=Ut[h]+T*es.l
 else: # existing cap retained, no stricter grid point.
  prev=q-F(1,10**9);assert B(h,m,prev).u<=Ut[h]+T*ent(h,m,prev).l
 tw+=q<old;tr+=q<old and old==1
assert (tw,tr)==(33,3)
print('all56 generic TDL positive-T conditional entropy exact selected and previous grid endpoints PASS,33 gains incl3 rescues',flush=True)
