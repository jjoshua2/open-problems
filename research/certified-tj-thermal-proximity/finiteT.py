"""Exact outward canonical finite-T event probability transfer; no eigensolver or nominal data."""
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import json,csv,math,sys
from thermal_cert import Interval,ln,exp,qdown,qup
if not __debug__:raise RuntimeError('exact assertions required')
PGRID=10**6
Ts=[F(x)for x in ('.005','.01','.02','.03','.05','.075','.1','.15','.2','.3','.5','1','2','5','10','20','50','100','250','500','1000')]
@lru_cache(None)
def logi(x):
 x=F(x);assert x>0
 q=ln(x,N=24)
 return Interval(qdown(q.lo,18),qup(q.hi,18))
@lru_cache(None)
def negexp(x):
 x=F(x);assert x<=0
 if x<-100:return Interval(F(0),F(1,2**100)) # e>2, hence e^x<2^-100
 q=exp(x,N=32,grid=30)
 return Interval(qdown(q.lo,24),qup(q.hi,24))
def logmeanexp_scaled(hist,T):
 # exact enclosure of T log mean exp(v/T), histogram with integer multiplicities.
 assert T>0 and all(type(n)is int and n>0 for n in hist.values())
 m=max(hist);D=sum(hist.values());s=Interval.exact(0)
 for v,n in hist.items():s+=F(n,D)*negexp((v-m)/T)
 assert s.lo>0 and s.hi>=s.lo
 # s∈(0,1], only directed no numerical exp overflow
 return Interval(m+T*logi(s.lo).lo,m+T*logi(s.hi).hi)
@lru_cache(None)
def kld(p,p0):
 assert 0<=p<=1 and 0<p0<1
 s=Interval.exact(0)
 if p:s+=p*logi(p/p0)
 if p<1:s+=(1-p)*logi((1-p)/(1-p0))
 return Interval(max(F(0),s.lo),max(F(0),s.hi))
def clamp(p):return min(F(1),max(F(0),p))
def floor_grid(x):return F(math.floor(clamp(x)*PGRID),PGRID)
def ceil_grid(x):return F(math.ceil(clamp(x)*PGRID),PGRID)
def rootbound(a,C,T,p0,upper):
 # inequality a*p+T KL(p||p0) <= C. Convex derivative monotone.
 # A rational p proved outside and on correct monotonic side excludes whole tail.
 def excl(k):
  p=F(k,PGRID)
  if upper and p==0:return False
  if not upper and p==1:return False
  z=a*p+T*kld(p,p0).lo
  if z<=C:return False
  if upper and p==1:return True
  if not upper and p==0:return True
  der=Interval.exact(a)+T*(logi(p/p0)-logi((1-p)/(1-p0)))
  return der.lo>=0 if upper else der.hi<=0
 if upper:
  if not excl(PGRID):return F(1)
  lo,hi=0,PGRID
  while hi-lo>1:
   m=(hi+lo)//2
   if excl(m):hi=m
   else:lo=m
  assert excl(hi);return F(hi,PGRID)
 else:
  if not excl(0):return F(0)
  lo,hi=0,PGRID
  while hi-lo>1:
   m=(hi+lo)//2
   if excl(m):lo=m
   else:hi=m
  assert excl(lo);return F(lo,PGRID)
def interval_from_constraints(constraints,T,p0):
 upper=F(1);lower=F(0);us='trivial';ls='trivial'
 for name,a,C in constraints:
  u=rootbound(a,C,T,p0,True);l=rootbound(a,C,T,p0,False)
  if u<upper:upper=u;us=name
  if l>lower:lower=l;ls=name
 assert 0<=lower<=upper<=1
 return lower,upper,ls,us
reg={r['instance']:r for r in csv.DictReader(open('registry_comparators.csv'))}
tilt=json.load(open('tilted_ground_certified.json'));H=json.load(open('histograms.json'))
extras=json.load(open('extra_tilt_certified.json'));base={(x['instance'],x['T']):x for x in json.load(open('base_finiteT_results.json'))['rows']}
out=[];summ=[]
for r in H['rows']:
 name=r['instance'];N=r['N'];D=r['dim'];h=r['h'];p0=F(r['p0'])
 obs='NN_hole_pairs'if h==2 else 'indicator_at_least_3_NN_pairs'
 zrows=[x for x in tilt if x['instance']==name and x['observable']==obs];assert len(zrows)==2
 zz={int(F(x['lambda_exact'])>0):x for x in zrows}
 urow=zz[1];lrow=zz[0];assert urow['strict'] and not lrow['strict']
 U=F(urow['trial_total_upper']);assert F(lrow['trial_total_upper'])==U
 if N==16:assert U==F(json.load(open('calibration_tile4_exact.json'))['E'])
 else:
  t=[x for x in json.load(open('trial_certified.json'))if 2*x['h_tile']==h and F(x['J'])==F(r['J'])]
  assert len(t)==1 and F(t[0]['total_upper'])==U
 lam=F(urow['lambda_exact']);Z=-F(urow['tilted_total_lower'])
 extra=[(F(x['lambda_exact']),-F(x['tilted_total_lower']))for x in extras if x['instance']==name and x['observable']==obs]
 assert all(F(x['trial_total_upper'])==U and x['source_sha']==r['source_sha'] for x in extras if x['instance']==name)
 pos=[(lam,Z)]+extra
 neg=F(lrow['lambda_exact']);Zn=-F(lrow['tilted_total_lower'])
 L0=F(reg[name]['physical_lower_exact'])*N;assert L0<=U and F(reg[name]['physical_lower_exact'])==F(urow['current_energy_lower'])
 Euni=F(r['uniform_energy_total']);assert U<Euni
 Ecomp=(D*Euni-U)/(D-1);assert Ecomp>U
 diag={-F(k):v for k,v in r['diagonal_trial_hist'].items()}
 he={F(k):v for k,v in r['reference_event_hist'].items()};hc={F(k):v for k,v in r['reference_other_hist'].items()}
 assert sum(diag.values())==r['masks'] and sum(he.values())==r['event_masks'] and sum(hc.values())==r['masks']-r['event_masks']
 LD=logi(F(D));ground=clamp((U+Z)/lam);case=[]
 for T in Ts:
  # Fupper + T ln D, best of valid Gibbs variational trial choices.
  pure=U+T*LD.hi
  uniform=Euni
  # Mixture eigenvalues are one distinguished pure trial and D-1 complement.
  # Exact Ecomp from full uniform trace; optimizing weights gives free energy bound.
  mixture=-logmeanexp_scaled({-U:1,-Ecomp:D-1},T).lo
  diagonal=-logmeanexp_scaled(diag,T).lo
  Bmethod,B=min({'pure':pure,'uniform':uniform,'pure_plus_uniform_complement':mixture,'hole_conditioned_diagonal':diagonal}.items(),key=lambda x:x[1])
  # Bare entropy cap and best-F cap do not use event ranks.
  naive_ground=ceil_grid((pure+Z)/lam)
  naive_pure=min(ceil_grid((pure+b)/a)for a,b in pos);naive_best=min(ceil_grid((B+b)/a)for a,b in pos)
  # Tight entropy reference for each exact tilted operator and zero-tilt registered lower.
  constraints=[(f'positive_tilt_{a}',a,B+b)for a,b in pos]+[('negative_tilt',neg,B+Zn),('registered_energy_lower',F(0),B-L0)]
  lo,hi,ls,us=interval_from_constraints(constraints,T,p0)
  # Pointwise reference: H >= -sum_w r(w) Pi_w, pinching to all hole masks.
  # Conditional entropy grouped under Boltzmann weights of r yields stronger inequality.
  refE=logmeanexp_scaled(he,T).hi;refC=logmeanexp_scaled(hc,T).hi
  diagcon=('pointwise_diagonal_entropy_reference',refC-refE,B+refC)
  l2,u2,lwhy,uwhy=interval_from_constraints([diagcon],T,p0)
  final_lo=max(lo,l2);final_hi=min(hi,u2)
  # Independently re-evaluate the original ground-tilt-only thermal comparator.
  base_l,base_u,_,_=interval_from_constraints([('positive_tilt',lam,B+Z),('negative_tilt',neg,B+Zn),('registered_energy_lower',F(0),B-L0)],T,p0)
  assert max(base_l,l2)==F(base[name,str(T)]['final_lower']) and min(base_u,u2)==F(base[name,str(T)]['final_upper'])
  assert final_lo<=final_hi and hi<=naive_best<=naive_pure
  row=dict(instance=name,observable=r['event'],T=str(T),dim=D,p0=str(p0),trial_U=str(U),ground_upper=str(ground),
           naive_ground_tilt_upper=str(naive_ground),naive_pure_upper=str(naive_pure),naive_best_F_upper=str(naive_best),B_candidates={k:str(qup(v,12))for k,v in {'pure':pure,'uniform':uniform,'pure_plus_uniform_complement':mixture,'hole_conditioned_diagonal':diagonal}.items()},
           B_selected=Bmethod,event_lower=str(lo),event_upper=str(hi),event_lower_method=ls,event_upper_method=us,
           reference_event_upper=str(qup(refE,12)),reference_other_upper=str(qup(refC,12)),
           reference_lower=str(l2),reference_upper=str(u2),final_lower=str(final_lo),final_upper=str(final_hi),
           final_lower_method=lwhy if l2>lo else ls,final_upper_method=uwhy if u2<hi else us,
           lower_improves_trivial=final_lo>0,upper_improves_trivial=final_hi<1,entropy_gain_over_naive=str(naive_best-final_hi),
           original_tilt_final_upper=base[name,str(T)]['final_upper'],additional_tilt_gain=str(F(base[name,str(T)]['final_upper'])-final_hi))
  assert final_hi<=F(base[name,str(T)]['final_upper'])
  out.append(row);case.append(row)
  print(name,str(T),'naive',float(naive_pure),'event',float(hi),'joint',float(final_hi),'lower',float(final_lo),row['final_upper_method'],row['B_selected'],flush=True)
 summ.append(dict(instance=name,observable=r['event'],dim=D,event_rank=r['event_rank'],event_masks=r['event_masks'],masks=r['masks'],p0=str(p0),ground_upper=str(ground),
                  lowT_strict_count=sum(F(x['T'])<=1 and x['upper_improves_trivial']for x in case),upper_count=sum(x['upper_improves_trivial']for x in case),lower_count=sum(x['lower_improves_trivial']for x in case),
                  diagonal_reference_gain_count=sum(F(x['reference_upper'])<F(x['event_upper']) or F(x['reference_lower'])>F(x['event_lower'])for x in case),
                  additional_tilt_gain_count=sum(F(x['additional_tilt_gain'])>0 for x in case),
                  selected_examples=[x for x in case if F(x['T'])in (F(1,20),F(1,10),F(1,5),F(1),F(50),F(100),F(1000))]))
assert len(out)==7*len(Ts)
result=dict(temperature_unit='kBT/t (dimensionless); energies TOTAL in t=1',ground_archive_manifest='430e57a1c7148f23b280472e2f433f47f8f73223',
            registry_csv_blob='0488ac594897cef6ca6d949fd0543af2109aaa0b',rows=out,summary=summ)
p=Path('finiteT_results.json')
if '--verify'in sys.argv:assert json.loads(p.read_text())==result
else:p.write_text(json.dumps(result,indent=2)+'\n')
print('PASS exact directed canonical probability bounds',len(out),'positive temperatures, strict upper',sum(x['upper_improves_trivial']for x in out),'strict lower',sum(x['lower_improves_trivial']for x in out),flush=True)
