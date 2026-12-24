"""Rigorous finite coupling/particle-hole transfer of existing lower certificates.
No optimization or new stochastic energy inference; exact Fraction arithmetic.
"""
from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache
from math import factorial,isqrt,lcm
import json,csv,re,sys
from collections import Counter
HERE=Path(__file__).parent;ROOT=HERE.parent
sys.path.insert(0,str(ROOT/'qmbl_density_transfer'));import transfer as old
sys.path.insert(0,str(ROOT/'lts_hubbard_gauge'));from transfer_joint import signed_coverage,joint_coefficients,coefficients
Q=10**12
# exact pi via Machin alternating arctan series and tight rational bracket from prior audited script
PLO,PHI=old.plo,old.phi
@lru_cache(None)
def cos_interval(r):
 r=r%1;r=min(r,1-r);x=r*(PLO+PHI)
 t=sum(((-1)**k*x**(2*k)/factorial(2*k) for k in range(20)),F(0))
 err=x**40/factorial(40)+r*(PHI-PLO)
 a=max(F(-1),t-err);b=min(F(1),t+err)
 lo=(Q*a).__floor__();hi=-(-Q*b).__floor__();assert -Q<=lo<=hi<=Q
 return lo,hi
@lru_cache(None)
def orbital_intervals(L,M,AP):
 a=[cos_interval(F(i,L)) for i in range(L)];b=[cos_interval(F(2*j+int(AP),2*M)) for j in range(M)]
 rows=[]
 for x0,x1 in a:
  for y0,y1 in b:
   prod=[x*y for x in (x0,x1) for y in (y0,y1)]
   rows.append((x0+y0,x1+y1,min(prod),max(prod)))
 return tuple(rows)
@lru_cache(None)
def kinetic_lower(L,M,AP,nu,nd,t1,t2):
 """Exact outward lower to 2D free dispersion −2t1(cx+cy)−4t2 cx cy."""
 assert 0<=nu<=L*M and 0<=nd<=L*M
 D=lcm(t1.denominator,t2.denominator);A=-2*int(t1*D);B=-4*int(t2*D)
 vals=[A*(a if A>=0 else b)*Q+B*(c if B>=0 else d) for a,b,c,d in orbital_intervals(L,M,AP)]
 vals.sort();return F(sum(vals[:nu])+sum(vals[:nd]),D*Q*Q*L*M)
@lru_cache(None)
def local8(L,M,bd,dens):
 signed_coverage(L,M,bd) # exact signed coverage, both original fixed/joint gauge witnesses
 cand={}
 for name,fun in [('HUB33-GF',coefficients),('HUB33-GJ',joint_coefficients)]:
  p,c,q=fun();mu=F(int(4*p[5]+4*p[6]+p[7]),q);cand[name]=(F(c,q)+dens*mu)/6
 # include earlier exact local certificate lines, with independent torus/seam coverage
 per=((L,0),(0,M))
 for c in old.C:
  if c['model']!='Hubbard':continue
  try:ncopy,mu=old.coverage(per,bd,'Hubbard',c['label'])
  except AssertionError:continue
  cand[c['label']]=(ncopy*c['c']+mu*dens)/c['divisor']
 k=max(cand,key=cand.get);return cand[k],k

def metadata_geometry(r):
 n=r['n'];s=r['lattice'];bd=r['boundary']
 if bd not in ('P','PA'):return None,'boundary unsupported'
 if s=='square':
  L=isqrt(n);M=L
  if L*L!=n:return None,'tilted/non-square periods unconfirmed'
 else:
  m=re.fullmatch(r'rectangular-(\d+)x(\d+)',s)
  if not m:return None,'geometry unconfirmed'
  L,M=map(int,m.groups());assert L*M==n
 if min(L,M)<3:return None,'cluster does not fit'
 return (L,M),None

def finite_pqg_snapshot():
 out={}
 d=ROOT/'lts_hubbard_finite_broad'
 for p in d.glob('*.exact.json'):
  m=re.search(r'L(\d+)_U(\d+)_nf(\d+)',p.name)
  if not m:continue
  L,U,nf=map(int,m.groups());x=json.loads(p.read_text());v=F(x['decimal']);key=(L,L,'P',nf,U)
  if key not in out or v>out[key][0]:out[key]=(v,p.name)
 # Prior original exact 8x8 doped extension, pinned research-index proof.
 x=json.loads((ROOT/'lts_hubbard_dual_extension/independent_result.json').read_text());key=(8,8,'P',28,8);v=F(x['decimal'])
 if key not in out or v>out[key][0]:out[key]=(v,'HUB-PQG-EXT12')
 return out

def candidates(r,pqg):
 geo,err=metadata_geometry(r)
 if err:return None,err
 L,M=geo;V=L*M;bd=r['boundary'];AP=bd=='PA';p=r['params'];U=F(str(p['U']));nf=int(p['Nf']);assert 0<=nf<=V
 if set(p)-{'Nf','U','t1','t2'}:return None,'additional interactions unsupported'
 t1=F(str(p.get('t1',1)));t2=F(str(p.get('t2',0)))
 if t1!=1:return None,'nearest hopping not unity'
 if t2 and AP:return None,'AP diagonal seam convention not assumed'
 if U<0 and (t2 or L%2 or M%2):return None,'PH requires even bipartite nearest-neighbor torus'
 nu=nd=nf;shift=F(0);target=U
 if U<0:
  # PH of down spin: repulsive U=-U sector (nf,V-nf), total V; attractive energy is repulsive minus |U|*nf.
  target=-U;nd=V-nf;shift=-target*nf/V
 dens=F(nu+nd,V)
 try:lo8,method=local8(L,M,bd,dens)
 except AssertionError:return None,'exact local coverage failed'
 bases=[(F(8),lo8,method)]
 # Same finite sector or all magnetizations at half-filling by SU(2).
 for (a,b,c,k,u),(v,source) in pqg.items():
  if (a,b,c)!=(L,M,bd):continue
  if nu==nd==k or (nu+nd==V and 2*k==V):bases.append((F(u),v,'finite-PQG:'+source))
 baseline=kinetic_lower(L,M,AP,nf,nf,F(1),t2)+(U*nf/V if U<0 else 0)
 best=baseline;win='elementary';arg=None
 for u,lo,source in bases:
  cap=target/u
  # Concave variational lower envelope: each lambda independently legal. Search compact rational grid, exact at endpoints.
  lamset={F(0),cap};lamset|={F(k,16) for k in range(1,int(cap*16)+1)}
  if cap>=1:lamset.add(F(1))
  for lam in sorted(lamset):
   assert lam>=0 and target-lam*u>=0
   val=lam*lo+kinetic_lower(L,M,AP,nu,nd,F(1)-lam,t2)+shift
   if val>best:best=val;win=source;arg=(lam,u,lo)
 return dict(raw=best,baseline=baseline,winner=win,arg=arg,shift=shift,nu=nu,nd=nd,periods=(L,M)),None

def main():
 rows=json.loads((HERE/'inputs.json').read_text());pr=json.loads((HERE/'prior_registry.json').read_text());pqg={} if '--local-only' in sys.argv else finite_pqg_snapshot();prefix='local_' if '--local-only' in sys.argv else ''
 out=[];imp=[];excl=[]
 for r in sorted(rows,key=lambda r:r['id']):
  x,err=candidates(r,pqg)
  if err:excl.append(dict(instance=r['id'],reason=err,source=r['source']));continue
  lo=F((x['raw']*10**6).__floor__(),10**6);elementary=x['baseline'];prior=F(pr[r['id']]['rational']) if r['id'] in pr else elementary
  if r['id']=='Hubbard/square_64_P_28_8':prior=max(prior,F(-33891,40000))
  comparator=r['listed_variational'] or r['listed_exact'] or r['listed_best'];n=r['n'];assert comparator is not None
  ref=F(str(comparator['e']))/n
  known=r['listed_exact'];cal=known is not None and known['s'] is None
  improved=lo>elementary and lo>prior
  if lo>ref:excl.append(dict(instance=r['id'],reason='lower above listed central value; manual check',source=r['source']));continue
  arg=x['arg'];rec=dict(instance=r['id'],sites=n,n_up=r['params']['Nf'],n_down=r['params']['Nf'],boundary=r['boundary'],U=r['params']['U'],t2=r['params'].get('t2',0),geometry=json.dumps(x['periods']),repulsive_n_up=x['nu'],repulsive_n_down=x['nd'],ph_shift_site=str(x['shift']),proof=x['winner'],lambda_value=str(arg[0]) if arg else '',base_U=str(arg[1]) if arg else '',base_lower=str(arg[2]) if arg else '',raw_lower=str(x['raw']),lower_site=str(lo),lower_total=str(lo*n),lower_site_decimal=float(lo),elementary_lower=str(elementary),prior_lower=str(prior),delta_site=str(lo-max(prior,elementary)),delta_decimal=float(lo-max(prior,elementary)),status='calibration' if cal else ('ready' if improved else 'not_improved'),improved=improved,listed_site=float(ref),listed_type=comparator['b'],listed_sigma_site=None if comparator['s'] is None else comparator['s']/n,source=r['source'],source_blob_sha=r['sha'])
  out.append(rec)
  if improved:imp.append(rec)
 for name,table in [('transfer_all.csv',out),('transfer_improved.csv',imp),('excluded.csv',excl)]:
  if not table:continue
  with (HERE/(prefix+name)).open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(table[0]));w.writeheader();w.writerows(table)
 print('rows',len(rows),'validated',len(out),'improved',len(imp),'calibration improvements',sum(x['status']=='calibration' for x in imp),'excluded',len(excl))
 print('improved by coupling',Counter(x['U'] for x in imp));print('excluded',Counter(x['reason'] for x in excl))
 for r in sorted(imp,key=lambda x:-x['delta_decimal'])[:15]:print(r['instance'],r['lower_site'],r['delta_decimal'],r['proof'])
if __name__=='__main__':main()
