from intervals import *
import json,hashlib
from pathlib import Path
from itertools import product
from functools import lru_cache
import plaque_primitives as pp
SRC={4:(F(3,10),'0.3','cfd832d89c66ba7d3f77b66a27d2bd8922009f1d'),8:(F(3,5),'0.6','7104933c10ffc818b6db6c10143ea8e032b4e491'),6:(F(7,8),'0.875','4520b4df9ded87f89567c4f0548aca5e21b92f45')}
for u,(n,ns,h) in SRC.items():
 raw=Path(f'source_{u}.json').read_bytes()
 check(hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()==h)
 # Read actual decimal exactly, no binary64 conversion.
 d=json.loads(raw,parse_float=F);check(d['params']=={'U':u,'n':n} and d['instance_id']==f'Hubbard/square_inf_{ns}_{u}' and d['boundary']=='TDL')
N=48;half=N//2
# Symmetric half-grid with cos(m k) via Chebyshev recurrence. Strip a=.5, T>=1;
# real other coordinate. |Im z|<=2 sinh(.5)/T<1.1<pi/2.
a=F(1,2);check((exp(a)-exp(-a)).upper()<F(11,10));check(PI.lower()>3)
trig=[]
for i in range(half):
 x=cos(PI*F(2*i+1,2*half))
 trig.append([I(1),x,2*x*x-1,4*x*x*x-3*x])
# 1D shifted N-point sum error <=2M/(e^(aN)-1); tensor two-variable <=4M/(...).
strip=exp(a*N)-1;check(strip.l>0)
def quadrature(T,mu):
 K={(i,j):I(0)for i,j in product(range(4),range(3))}
 pressure=I(0)
 for x in trig:
  for y in trig:
   f=exp((2*(x[1]+y[1])+mu)/T);p=f/(1+f)
   pressure+=log(1+f)
   for i,j in K:K[i,j]+=p*x[i]*y[j]
 # log bound absolute <=4+(5+|mu|)/T on either one-variable strip.
 pl=expand(pressure/half**2, (4*(4+(5+abs(mu))/T)/strip).upper())
 # logistic magnitude <=1; other cosine on real line <=1. Use safe larger M.
 for i,j in K:K[i,j]=expand(K[i,j]/half**2,(8*exp(a*max(i,j))/strip).upper())
 return pl,K
def determinant(A):
 # integer Bareiss exact division with SPD pivots; negative or zero pivot
 # on M^- would make its lower-det unusable, so check PD first.
 B=[r[:] for r in A];n=len(B);p=1
 for k in range(n-1):
  q=B[k][k];check(q>0)
  for i in range(k+1,n):
   for j in range(k+1,n):
    z=B[i][j]*q-B[i][k]*B[k][j];check(z%p==0)
    B[i][j]=z//p
  p=q
 if n:check(B[-1][-1]>0)
 return B[-1][-1]if n else 1
def matrices(K,coords):
 ks=[[K[abs(x-a),abs(y-b)]for a,b in coords]for x,y in coords]
 mid=[[p.l+p.u for p in row]for row in ks];rad=max(sum(p.u-p.l for p in row)for row in ks);m=len(coords)
 mats=[[[mid[i][j]+s*rad*(i==j)for j in range(m)]for i in range(m)]for s in [-1,1]]
 for M in mats:determinant(M)
 return mats
def patch(Kup,Kdn,u,T,d):
 coords=list(product(range(d[0]),range(d[1])));m=len(coords)
 up=matrices(Kup,coords);dn=matrices(Kdn,coords)
 V=exp(F(u,T))-1;check(V.l>=0);Z=[]
 for A,B,v in zip(up,dn,[V.lower(),V.upper()]):
  z=F()
  for k in range(m+1):
   vals=sum(determinant([[A[i][j]for j in S]for i in S])*determinant([[B[i][j]for j in S]for i in S]) for S in combinations(range(m),k))
   z+=v**k*F(vals,(2*D)**(2*k))
  Z.append(z)
 check(Z[0]<=Z[1])
 return I.raw(log(Z[0]).l,log(Z[1]).u)/m
@lru_cache(None)
def tile(u,T,t):
 out={}
 for k,es in pp.spectra(u,t).items():
  lo=hi=0
  for a,b,m in es:
   lo+=m*pp.exp_fixed(-b/T)[0];hi+=m*pp.exp_fixed(-a/T)[1]
  check(lo>0 and hi>=lo)
  out[k]=I.raw(I(F(lo,pp.S0)).l,I(F(hi,pp.S0)).u)
 return out
def plaque_L(u,T,n,h):
 z=sum(v*exp(h*sum(k)/T) for k,v in tile(u,T,2).items())
 return (u*n/2+h*n-T*log(z)/4).lower()
def plaque_U(u,T,n,p):
 check(len(p)==25 and min(p)>0 and sum(p)==1)
 ps=dict(zip(product(range(5),repeat=2),p))
 check(sum(i*x for (i,j),x in ps.items())==2*n and sum(j*x for (i,j),x in ps.items())==2*n)
 return (u*n/2+T*sum(x*(log(x)-log(tile(u,T,1)[k]))for k,x in ps.items())/4).upper()
GROUND={4:(F(-934011917,10**9),F(-86609,100000)),8:(F(-250063312472133,200000000000000),F(-2891337,3125000)),6:(F(-538811783,500000000),F(-1488291327,2000000000))}
KIN={4:F(-93884351,100000000),8:F(-1437416399,1000000000),6:F(-401942889,250000000)}
def entropy(n):
 p=n/2;return (-2*(p*log(p)+(1-p)*log(1-p))).upper()
def atomic_floor(u,T,n,mu):
 z=1+2*exp(mu/T)+exp((2*mu-u)/T)
 return (mu*n-T*log(z)).lower()+KIN[u]
def floorgrid(x,m=10**9):z=x*m;return F(z.numerator//z.denominator,m)
def ceilgrid(x,m=10**9):return -floorgrid(-x,m)
out=[]
for r in json.load(open('witness.json')):
 u=r['U'];T=r['T'];n=F(r['n']);check(n==SRC[u][0] and T in (1,2,4,8))
 mu,nu=map(F,r['mu']);P,K=quadrature(T,mu);Q,L=quadrature(T,nu)
 traces=[]
 for dims in [(2,2),(4,2),(3,3)]:
  z=patch(K,L,u,T,dims)
  traces.append(u*n/2+mu*n/2+nu*(1-n/2)-T*(P+Q+z))
 lp=plaque_L(u,T,n,F(r['h2']));up=plaque_U(u,T,n,[F(x,r['den'])for x in r['p']])
 al=atomic_floor(u,T,n,F(r['atom_mu']));el=GROUND[u][0]-T*entropy(n)
 U=min(up,GROUND[u][1]);check(max([lp,al,el]+[x.lower()for x in traces])<=U)
 row=dict(n=str(n),U=u,T=T,mu=r['mu'],same_mu_lower_2x2=str(floorgrid(traces[0].lower())),same_mu_upper_2x2_formula=str(ceilgrid(traces[0].upper())),lower_4x2=str(floorgrid(traces[1].lower())),lower_3x3=str(floorgrid(traces[2].lower())),gain4x2_strict=str(floorgrid(traces[1].lower()-traces[0].upper())),gain3x3_strict=str(floorgrid(traces[2].lower()-traces[0].upper())),lower_scaled_plaquette=str(floorgrid(lp)),lower_atomic_kinetic=str(floorgrid(al)),lower_ground_entropy=str(floorgrid(el)),upper_plaquette=str(ceilgrid(up)),upper=str(ceilgrid(U)))
 out.append(row);print(row,flush=True)
check(len(out)==12 and len(set((r['U'],r['T'])for r in out))==12)
final=[]
for r in out:
 u=r['U'];T=F(r['T'])
 def lows(rr):
  base=max(F(rr[k])for k in ['lower_scaled_plaquette','lower_atomic_kinetic','lower_ground_entropy','same_mu_lower_2x2'])
  return base,max(base,F(rr['lower_4x2']),F(rr['lower_3x3']))
 old,new=lows(r)
 for rr in out:
  t=F(rr['T'])
  if rr['U']!=u or t<=T:continue
  q=T/t;a,b=lows(rr)
  old=max(old,(1-q)*GROUND[u][0]+q*a)
  new=max(new,(1-q)*GROUND[u][0]+q*b)
 U=F(r['upper']);check(old<=new<=U)
 final.append(dict(n=r['n'],U=u,T=str(T),old_combined=str(floorgrid(old)),new_combined=str(floorgrid(new)),upper=str(U),gain=str(floorgrid(new)-floorgrid(old)),strict=floorgrid(new)>floorgrid(old)))
 print('COMBINED',final[-1],flush=True)
Path('rows.json').write_text(json.dumps(out,indent=2)+'\n')
Path('combined.json').write_text(json.dumps(final,indent=2)+'\n')
