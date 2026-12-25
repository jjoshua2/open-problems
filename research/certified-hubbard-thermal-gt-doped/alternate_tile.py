from intervals import *
import plaque_primitives as pp
from itertools import product,combinations
import sympy as s,json
from math import floor,ceil
from functools import lru_cache
# alternate exact spin-major matrix and sector Sturm; tighter isolations and independent directed exp/log.
@lru_cache(None)
def levels(u,t,n,m):
 W=[sum(1<<a for a in p)+sum(1<<(4+b)for b in q) for p in combinations(range(4),n)for q in combinations(range(4),m)]
 ix={w:i for i,w in enumerate(W)};A=s.zeros(len(W))
 for i,p in enumerate(W):
  A[i,i]=u*(p&(p>>4)&15).bit_count()-s.Rational(u*(n+m),2)
  for x,y in [(0,1),(0,2),(1,3),(2,3)]:
   for sp in [0,4]:
    a,b=x+sp,y+sp
    if ((p>>a)^(p>>b))&1:
     mask=((1<<b)-1)^((1<<(a+1))-1)
     A[ix[p^(1<<a)^(1<<b)],i]=-t*(-1)**((p&mask).bit_count())
 assert A==A.T
 poly=A.charpoly().as_poly();assert poly.all_coeffs()==pp.H(4,n,m,u,t).charpoly().all_coeffs()
 # 10^-15 instead of 10^-12
 es=poly.intervals(eps=s.Rational(1,10**15));assert sum(m for _,m in es)==len(W)
 return [(F(a),F(b),m)for (a,b),m in es]
def tile(u,t,T):
 Z={}
 for i,j in product(range(5),repeat=2):
  es=levels(u,t,i,j)
  Z[i,j]=sum(m*I.raw(exp(-b/T).l,exp(-a/T).u) for a,b,m in es)
 return Z
G={4:(F('-.934011917'),F('-.86609')),8:(F('-1.250316562360665'),F('-.92522784')),6:(F('-1.077623566'),F('-.7441456635'))}
K={4:F('-.93884351'),8:F('-1.437416399'),6:F('-1.607771556')}
R=json.load(open('rows.json'));W=json.load(open('witness.json'));C=json.load(open('combined.json'))
for r,w in zip(R,W):
 assert (r['n'],r['U'],r['T'])==(w['n'],w['U'],w['T'])
 u=r['U'];n=F(r['n']);T=F(r['T']);h=F(w['h2'])
 ps=dict(zip(product(range(5),repeat=2),[F(p,w['den'])for p in w['p']]))
 assert min(ps.values())>0 and sum(ps.values())==1
 assert sum(p*i for (i,j),p in ps.items())==sum(p*j for(i,j),p in ps.items())==2*n
 # Choose a suitable number of tiles exactly equal to p denominator, then no type rounding at all.
 assert all((p*w['den']).denominator==1 for p in ps.values())
 # Independent compatible finite square examples L=4*den gives V/4=4 den² exact type counts (huge proof only).
 M=4*w['den']**2; assert all((M*p).denominator==1 for p in ps.values())
 z=tile(u,2,T);zl=sum(v*exp(h*(i+j)/T)for(i,j),v in z.items())
 low=(u*n/2+h*n-T*log(zl)/4).lower()
 assert low>=F(r['lower_scaled_plaquette'])
 z=tile(u,1,T)
 U=(u*n/2+T/4*sum(p*(log(p)-log(z[k]))for k,p in ps.items())).upper()
 assert U<=F(r['upper_plaquette'])
 assert min(U,G[u][1])<=F(r['upper'])
 mu=F(w['atom_mu']);atom=(mu*n-T*log(1+2*exp(mu/T)+exp((2*mu-u)/T))).lower()+K[u]
 assert atom>=F(r['lower_atomic_kinetic'])
 e=n/2;ent=(-2*(e*log(e)+(1-e)*log(1-e))).upper()
 assert G[u][0]-T*ent>=F(r['lower_ground_entropy'])
 print(n,u,T,'alternate sectors, positive type and all common anchors pass',flush=True)
def fl(x):return F(floor(x*10**9),10**9)
for p in C:
 u=p['U'];t=F(p['T'])
 cand=[q for q in R if q['U']==u and q['T']>=t]
 o,v=[max(G[u][0]+t/q['T']*(max(F(q[k])for k in ['lower_atomic_kinetic','lower_ground_entropy','lower_scaled_plaquette','same_mu_lower_2x2']+(['lower_4x2','lower_3x3']if new else []))-G[u][0])for q in cand)for new in [False,True]]
 assert fl(o)==F(p['old_combined']) and fl(v)==F(p['new_combined']) and fl(v)-fl(o)==F(p['gain'])>0
 assert F(p['upper'])==F([q for q in cand if q['T']==t][0]['upper'])
print('PASS 150 alternate exact sector polynomials, 12 canonical trial/ground/atomic anchors, 12 exact composite gains')
