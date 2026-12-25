from intervals import *
import json,hashlib
from pathlib import Path
from itertools import product
from functools import lru_cache
# Directly certified temperatures, same fugacity chosen by a bounded numerical proposal
ROWS=[(1,2,'-1.080'),(1,4,'-2.277'),(1,8,'-4.797'),(1,12,'-6.954'),(2,2,'-1.021'),(2,4,'-2.076'),(2,8,'-4.238'),(2,12,'-6.376'),(4,2,'-1.004'),(4,4,'-2.014'),(4,8,'-4.049'),(4,12,'-6.094'),(8,2,'-1.000'),(8,4,'-2.002'),(8,8,'-4.007'),(8,12,'-6.016')]
SRC={2:'1cf1ce3a4d8174fe10c549cde92286fb0928ca7c',4:'d2142e63d89eb2fde7f3e6916fcae1dba0c23629',8:'eba7ebaa7dc1544d81c780345468d80ea5e79543',12:'f43e1be00d0b066f18c3bf86d8ab3f8a30fbed4d'}
for u,h in SRC.items():
 raw=Path(f'source_{u}.json').read_bytes()
 check(hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()==h)
 d=json.loads(raw);check(d['params']=={'U':u,'n':1} and d['instance_id']==f'Hubbard/square_inf_1_{u}' and d['boundary']=='TDL')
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
def patch(K,u,T,d):
 coords=list(product(range(d[0]),range(d[1])));m=len(coords)
 ks=[[K[abs(x-a),abs(y-b)]for a,b in coords]for x,y in coords]
 # Integers on 2D scale: midpoint and radius are exact for all entries.
 mid=[[p.l+p.u for p in row]for row in ks]
 rad=max(sum(p.u-p.l for p in row)for row in ks);den=2*D
 mats=[[[mid[i][j]+s*rad*(i==j)for j in range(m)]for i in range(m)]for s in [-1,1]]
 # Check SPD by Sylvester leading minors (Bareiss no pivot as SPD).
 for M in mats:determinant(M)
 V=exp(F(u,T))-1;check(V.l>=0)
 Z=[]
 for M,v in zip(mats,[V.lower(),V.upper()]):
  z=F()
  for k in range(m+1):
   vals=sum(determinant([[M[i][j]for j in S]for i in S])**2 for S in combinations(range(m),k))
   z+=v**k*F(vals,den**(2*k))
  Z.append(z)
 check(Z[0]<=Z[1])
 return I.raw(log(Z[0]).l,log(Z[1]).u)/m
def dimer_upper(u,T):
 R=I(u*u+16).sqrt()
 Z=I(3)+4*(exp((F(u,2)+1)/T)+exp((F(u,2)-1)/T))+3*exp(F(u,T))+exp((u+R)/(2*T))+exp((u-R)/(2*T))
 return (F(u,2)-T*log(Z)/2).upper()
def atomic_floor(u,T):
 return F(u,2)-T*log(2+2*exp(F(u,2)/T)).upper()-F(81056947,50000000)
def floorgrid(x,m=10**9):z=x*m;return F(z.numerator//z.denominator,m)
def ceilgrid(x,m=10**9):return -floorgrid(-x,m)
import plaque_primitives as pp
@lru_cache(None)
def plaque_trace(u,T,t):
 lo=hi=0
 for es in pp.spectra(u,t).values():
  for a,b,m in es:
   lo+=m*pp.exp_fixed(-b/T)[0];hi+=m*pp.exp_fixed(-a/T)[1]
 check(lo>0 and hi>=lo)
 return F(lo,pp.S0),F(hi,pp.S0)
def plaque_bounds(u,T):
 low=F(u,2)-F(T,4)*pp.log_upper_lower(plaque_trace(u,T,2)[1])[1]
 high=F(u,2)-F(T,4)*pp.log_upper_lower(plaque_trace(u,T,1)[0])[0]
 return low,high

GROUND={2:F(-10835709,8000000),4:F(-108778831,100000000),8:F(-34457917,50000000),12:F(-49138667,100000000)}
out=[]
for T,u,mu in ROWS:
 mu=F(mu);P,K=quadrature(T,mu)
 traces=[]
 for dims in [(2,2),(4,2),(3,3)]:
  z=patch(K,u,T,dims)
  f=mu+F(u,2)-T*(2*P+z)
  traces.append(f)
 # comparison with *upper* endpoint of smaller-patch expression at identical reference,
 # not just its weaker rounding. Each lower is a valid lower of actual F.
 Ud=dimer_upper(u,T);Lp,Up=plaque_bounds(u,T);U=min(Ud,Up);check(Lp<=U)
 check(all(f.lower()<=U for f in traces))
 gain=traces[2].lower()-traces[0].upper()
 row={'U':u,'T':str(T),'mu':str(mu),'same_mu_lower_2x2':str(floorgrid(traces[0].lower())),'same_mu_upper_2x2_formula':str(ceilgrid(traces[0].upper())),'lower_4x2':str(floorgrid(traces[1].lower())),'lower_3x3':str(floorgrid(traces[2].lower())),'upper_dimer':str(ceilgrid(Ud)),'upper_plaquette':str(ceilgrid(Up)),'lower_scaled_plaquette':str(floorgrid(Lp)),'lower_ground_entropy':str(floorgrid(GROUND[u]-2*T*LN2.upper())),'gain3x3_strict':str(floorgrid(gain)),'strict':gain>0,'gain4x2_strict':str(floorgrid(traces[1].lower()-traces[0].upper()))}
 out.append(row);print(row,flush=True)
# Spectral interpolation over any higher checked T' with certified ground floor.
# Compare enlarged-patch method with the prior same-reference 2x2 formula and
# both methods' strongest valid interpolations and explicit other baselines.
final=[]
for r in out:
 u=r['U'];T=F(r['T'])
 atom=atomic_floor(u,T)
 # Repulsive atomic at half: f=U/2−T ln(2+2 exp(U/(2T))). K>=−16/pi²,
 # the rounded kinetic constant from prior audit is conservative.
 common=[F(r['lower_scaled_plaquette']),F(r['lower_ground_entropy']),floorgrid(atom)]
 old=max(common+[F(r['same_mu_lower_2x2'])])
 new=max(common+[F(r['lower_3x3']),F(r['lower_4x2']),old])
 for rr in out:
  t=F(rr['T'])
  if rr['U']!=u or t<=T:continue
  q=T/t
  comm=[F(rr['lower_scaled_plaquette']),F(rr['lower_ground_entropy']),floorgrid(atomic_floor(u,t))]
  old=max(old,(1-q)*GROUND[u]+q*max(comm+[F(rr['same_mu_lower_2x2'])]))
  new=max(new,(1-q)*GROUND[u]+q*max(comm+[F(rr['lower_3x3']),F(rr['lower_4x2']),F(rr['same_mu_lower_2x2'])]))
 U=min(F(r['upper_dimer']),F(r['upper_plaquette']))
 check(new>=old and new<=U)
 final.append(dict(U=u,T=str(T),old_combined=str(floorgrid(old)),new_combined=str(floorgrid(new)),upper=str(U),gain=str(floorgrid(new-old)),strict=floorgrid(new)>floorgrid(old)))
 print('COMBINED',final[-1],flush=True)
Path('combined.json').write_text(json.dumps(final,indent=2)+'\n')
Path('rows.json').write_text(json.dumps(out,indent=2)+'\n')
