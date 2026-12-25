import json,sys,hashlib
from fractions import Fraction as F
d=json.load(sys.stdin);out=[]
assert all(x['margins']==125 and x['minmargin']>0 for x in d['results'])
for m in d['metadata']:
 b=m['raw'].encode();assert hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()==m['sha']
 z=json.loads(b);nn,uu=m['id'].split('_');n=F(nn);U=int(uu);ID=z['instance_id']
 assert z['model']=='Hubbard' and z['lattice']=='square' and z['boundary']=='TDL' and z['n_sites']=='inf' and set(z['params'])=={'U','n'} and F(str(z['params']['n']))==n and F(str(z['params']['U']))==U
 # Upper values from latest independently audited TDL tables (not nominal extrapolations).
 E=F({'0.3_4':'-86609/100000','0.5_4':'-2761/2500','0.6_4':'-56567/50000','0.75_4':'-5390159/5000000','0.8_4':'-25751637/25000000','0.875_4':'-75764211/80000000','0.875_12':'-537201893/1000000000'}[m['id']])
 assert any(l.startswith('| '+ID+' |') and str(E) in l for l in d['registry_rows'])
 prior=next(x for x in d['prior'] if x['id']==ID);assert prior['source_blob']==m['sha']
 dmin=F(prior['D_lower']);dmax=min(F(prior['D_upper']),n*n/4,(E-F(d['kinetic'][str(n)]))/U);smin=F(prior['singlet_lower']);assert 0<=dmin<=dmax<=n/2
 # pointwise n_i n_j>=n_i+n_j-1-D_i-D_j, n_i n_j>=singlet P_ij, 
 # and Robertson with ||current||<=2, |K|/N>=-E+U dmin:
 C0lo=max(F(0),4*n-4*dmax-2,2*smin);C0hi=min(4*n,2*(n+2*dmax)-(-E+U*dmin)**2/16)
 lo=C0lo;hi=C0hi;sh=[]
 for r in d['results']:
  if r['U']!=U:continue
  v=F(r['v']);L=F(next(x['lower']for x in r['rows']if F(x['n'])==n));c=(L-E)/v
  if v>0:lo=max(lo,c)
  else:hi=min(hi,c)
  sh.append(dict(v=str(v),L=str(L),C_endpoint=str(c),strict=(c>C0lo if v>0 else c<C0hi)))
 assert C0lo<=lo<=hi<=C0hi
 T=n-n*n+2*dmax
 def derived(l,h):
  # `C` per site, 2 nn bonds/site. S_q= <|sum(n_i-n)e^-iqi|²>/N².
  # Fourier mass <= (2T +/- moment)/4 at exact staggered/longwave endpoints,
  # and near-zero w>=1 or near-staggered w<=-1 mass bound divisor 3.
  checker=min(T,(2*T-(l-2*n*n))/4); cbroad=min(T,(2*T-(l-2*n*n))/3)
  near0=min(T,(2*T+(h-2*n*n))/3)
  gradient=max((-E+U*dmin)**2/16,2*(n+2*dmin)-h,F(0))
  unequal=max(gradient/4,2*n-2*dmax-h,F(0))
  return dict(staggered_M2_upper=checker,near_staggered_mass_upper=cbroad,low_q_w_ge_1_mass_upper=near0,gradient2_mean_per_bond_lower=gradient,unequal_density_neighbor_probability_lower=unequal)
 a=derived(C0lo,C0hi);b=derived(lo,hi)
 row=dict(id=ID,U=U,n=str(n),Dmin=str(dmin),Dmax=str(dmax),E_upper=str(E),baseline=[str(C0lo),str(C0hi)],C_interval=[str(lo),str(hi)],candidate_fields=sh,covariance_about_n_bond=[str(lo/2-n*n),str(hi/2-n*n)],baseline_derived={k:str(v)for k,v in a.items()},derived={k:str(v)for k,v in b.items()},strict_derived=[k for k in a if a[k]!=b[k]],strict_lower=lo>C0lo,strict_upper=hi<C0hi)
 out.append(row)
 print(ID,'prior C',float(C0lo),float(C0hi),'new',float(lo),float(hi),'cov',float(lo/2-n*n),float(hi/2-n*n),'checker M²',float(a['staggered_M2_upper']),float(b['staggered_M2_upper']),'near0',float(a['low_q_w_ge_1_mass_upper']),float(b['low_q_w_ge_1_mass_upper']),'gradient²',float(a['gradient2_mean_per_bond_lower']),float(b['gradient2_mean_per_bond_lower']),'Pdiff',float(b['unequal_density_neighbor_probability_lower']))
print('FINAL',json.dumps(out))
