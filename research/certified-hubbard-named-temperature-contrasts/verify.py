from fractions import Fraction as F
import sys,json
from itertools import combinations
sys.path.insert(0,'qmbl_hubbard_gt_patch')
from intervals import log
high=json.loads(sys.argv[1]);low=json.loads(sys.argv[2]);ground=json.loads(sys.argv[3])
G={(F(x['n']),F(x['U'])):x for x in ground}; L={(F(x['n']),F(x['U']),F(x['T'])):x for x in low}
H={(F(x['n']),F(x['U']),F(x['T'])):x for x in high}
models=sorted(set((n,u)for n,u,t in H))
# Strong current same-density ground floors (exact from registry latest pinned).
g={(F(1),2):(F('-1.354463625'),F('-1.1483222')),(F(1),4):(F('-1.08778831'),F('-.8086979')),(F(1),6):(F('-.85394084'),F('-.61343')),(F(1),8):(F('-.68915834'),F('-.48756')),(F(1),12):(F('-.49138667'),F('-.34140')),(F('.3'),4):(F('-.934011917'),F('-.86609')),(F('.3'),8):(F('-.93372841'),F('-.81877')),(F('.6'),4):(F('-805908163326797/600000000000000'),F('-1.13134')),(F('.6'),8):(F('-1.250316562360665'),F('-.92522784')),(F('.875'),2):(F('-1.426714758439404'),F('-1.24442')),(F('.875'),4):(F('-1.254339563'),F('-.94206879')),(F('.875'),6):(F('-1.077623566'),F('-.7441456635')),(F('.875'),8):(F('-.95859209'),F('-.580227')),(F('.875'),12):(F('-.82801446'),F('-.537201893'))}
kf={F(1):F('-1.62113894'),F('.3'):F('-.93884351'),F('.6'):F('-1.437416399'),F('.875'):F('-1.607771556')}
def iv(n,u,t):
 # all bounds on canonical compatible balanced thermodynamic-sequence means.
 d0=n*n/4;eL,eU=g[n,u]
 if t>=1:
  z=list(map(F,H[n,u,t]['new']));dlo,dhi,slo,shi,klo,khi,elo,ehi=z
  assert 0<=dlo<=dhi<=d0 and klo<=khi<=0
  return dict(D=(dlo,dhi),K=(klo,khi),E=(elo,ehi),S=(slo,shi),src='independently audited high-T pressure polytope')
 z=L[n,u,t]['canonical_reference'];dlo,dhi=F(z['d_lower']),min(d0,F(z['d_upper']))
 if t==0:
  z=G[n,u];dlo=max(dlo,F(z['D_min']));dhi=min(dhi,F(z['D_max']))
  # independent stronger current exact energy secants where applicable.
  a=[(0,kf[n])]+[(v,x)for (m,v),(x,y)in g.items()if m==n]
  if n==1:a+=[(-v,x-F(v,2))for v,x in a if v>0]
  for v,x in a:
   if v>u:dlo=max(dlo,(x-eU)/(v-u))
   elif v<u:dhi=min(dhi,(eU-x)/(u-v))
  # exact ground E and same-state K=E−UD. No S inference at T=0, possible degeneracy/mixed state.
  elo,ehi=eL,eU;s=None
 else:
  p=n/2;ent=(-2*(p*log(p)+(1-p)*log(1-p))).upper()
  elo=eL;ehi=min(eU+t*ent,u*d0);s=(F(0),ent)
 assert 0<=dlo<=dhi<=d0
 klo=max(kf[n],elo-u*dhi);khi=min(F(0),ehi-u*dlo);assert klo<=khi
 return dict(D=(dlo,dhi),K=(klo,khi),E=(elo,ehi),S=s,src='independent canonical dimer reference + ground energy' if t else 'independent ground full-Fock D + exact current ground secants')
out=[];table=[]
for n,u in models:
 ts=sorted(t for (nn,uu,t)in set(H)|set(L)if (nn,uu)==(n,u))
 assert ts==list(map(F,["0","1/100","1/40","1/20","1/10","1/5","1/2","1","2","4","8"]))
 M={t:iv(n,u,t)for t in ts}
 for t,r in M.items():
  table.append(dict(n=str(n),U=str(u),T=str(t),**{k:([str(x)for x in v]if isinstance(v,tuple)else v)for k,v in r.items()}))
 for cold,hot in combinations(ts,2):
  a,b=M[cold],M[hot]
  # preserve all overlaps and strict reverse changes.
  result={}
  for k in ['D','K','E']:
   l,h=a[k];Lh,Hh=b[k];inc=Lh-h;dec=l-Hh
   assert not (inc>0 and dec>0)
   result[k]={'status':'increase'if inc>0 else 'decrease'if dec>0 else 'overlap','margin':str(max(inc,dec,F(0)))}
  # local moment 4Sz² = P_single = n−2D, charge variance <(n_i−n)^2>=n−n²+2D, each spin averaged NN real g=-K/8.
  dd=result['D'];kk=result['K']
  result['single_probability']={'status':{'increase':'decrease','decrease':'increase','overlap':'overlap'}[dd['status']],'margin':str(2*F(dd['margin']))}
  result['charge_variance']={'status':dd['status'],'margin':str(2*F(dd['margin']))}
  result['mean_real_NN_hop']={'status':{'increase':'decrease','decrease':'increase','overlap':'overlap'}[kk['status']],'margin':str(F(kk['margin'])/8)}
  out.append(dict(n=str(n),U=str(u),cold=str(cold),hot=str(hot),uses_high_pressure=hot>=1,result=result))
print(json.dumps(dict(table=table,pairs=out),separators=(',',':')))
