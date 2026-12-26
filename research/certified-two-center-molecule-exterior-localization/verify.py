from fractions import Fraction as F
from math import factorial
from pathlib import Path
import json,hashlib
G=10**35
def dn(x,n=G):return F(x.numerator*n//x.denominator,n)
def up(x,n=G):return -dn(-x,n)
def expneg(x):
 assert x>=0;k=0
 while x>1:x/=2;k+=1
 s=sum(x**j/factorial(j)for j in range(60));t=x**60/factorial(60)/(1-x/61)
 l,h=dn(s),up(s+t)
 for j in range(k):l,h=dn(l*l),up(h*h)
 return dn(1/h),up(1/l)
# Newton potential of normalized exp(-2*z*r) density at distance r.
def pot(z,r):
 el,eh=expneg(2*z*r);return 1/r-eh*(1/r+z),1/r-el*(1/r+z)
def pair_sep_upper(z,R):
 u=z*R;el,_=expneg(2*u)
 return z*(1/u-el*(u*u/6+3*u/4+F(11,8)+1/u))
def source(path,sha):
 raw=Path(path).read_bytes();assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()==sha
 d=json.loads(raw);assert d['params']['basis']=='none'and d['params']['N_up']==d['params']['N_dn']==1 and d['boundary']=='O';return d
out=[]
for name,path,sha in [('H2','chain_2_O_R1.4_none.json','e9c58cb7f331dda7cbec8119559f5a449a1b4a91'),('HHe','HHe-R1.4632_q1_s0_none.json','d2593f7b84f0c871428bff46ee9bc7200e605201')]:
 o=source(path,sha)
 if name=='H2':
  R=F(str(o['params']['R']));assert R==F(7,5);nn=1/R;h0=F('-1.2842693');h1=F('-.615')
  # independently normalized atomic exponent-z orbitals centered on different nuclei; labeled spin product.
  # T=z², own nucleus attraction -2z, two foreign attractions, interelectronic separated convolution, nuclear nn.
  cand=[]
  for j in range(18,24):
   z=F(j,20);U=z*z-2*z-2*pot(z,R)[0]+pair_sep_upper(z,R)+nn;cand.append((U,z))
  U,z=min(cand)
  start=R/2;far=lambda a:2/(a-start)
  center='nuclear midpoint'
 else:
  p=o['params'];assert p['charge']==1 and p['geometry'][0]['el']=='He' and p['geometry'][0]['r']==[0,0,0] and p['geometry'][1]['el']=='H' and p['geometry'][1]['r'][:2]==[0,0]
  R=F(str(p['geometry'][1]['r'][2]));assert R==F(1829,1250);nn=2/R;h0=F('-2.713753');h1=F('-1.395')
  # both opposite-spin electrons in normalized exponent-z orbital about helium center; direct self Coulomb 5z/8.
  cand=[]
  for j in range(30,38):
   z=F(j,20);U=z*z-4*z-2*pot(z,R)[0]+5*z/8+nn;cand.append((U,z))
  U,z=min(cand);start=R;far=lambda a:2/a+1/(a-R)
  center='helium nucleus'
 U=up(U,10**12);threshold=h0+nn;assert U<threshold
 # Existing audited rank-one bound gives a coarse essential threshold h0+h1+nn.
 # H2 trial doesn't beat this coarse threshold; use actual exterior localization proof of threshold (see README).
 rank_essential=h0+h1+nn
 prior=json.loads(Path('current_anchors.json').read_text());L=F(next(x for x in prior['rows']if x.startswith(o['instance_id']+',' )).split(',')[2]);assert L<=U
 if U<rank_essential:
  overlap_defect=(U-L)/(rank_essential-L);assert overlap_defect>F(4,5) # weak spectral overlap retained as nonwin
  print('coarse overlap deficit noninformative',float(overlap_defect))
 else:overlap_defect=None;print('coarse rank separation fails for simple trial; no fidelity inference')
 print(name,'trial exponent',z,'trial upper',float(U),'exterior ionization lower',float(threshold),'gap',float(threshold-U),'coarse rank-essential comparison',U<rank_essential)
 # per-labelled electron radial tail, rational grid optimization, all selected paths valid exact inequalities.
 radii=[F(i,4)for i in range(81)];P=[F(1)]*len(radii);steps=[None]*len(radii)
 for i,b in enumerate(radii):
  for j,a in enumerate(radii[:i]):
   if a<=start:continue
   delta=threshold-U-far(a)
   if delta<=0:continue
   cap=up(P[j]/(1+2*(b-a)**2*delta),10**15)
   if cap<P[i]:P[i]=cap;steps[i]=j
 # All paths independent exact justifications; no numerical optimizer.
 for i,j in enumerate(steps):
  if j is not None:
   a,b=radii[j],radii[i];delta=threshold-U-far(a);assert delta>0 and P[i]>=P[j]/(1+2*(b-a)**2*delta)
  else:assert P[i]==1
 rr=[]
 for b in map(F,[3,4,5,6,8,10,12,15,20]):
  i=int(4*b);p=P[i];both=max(F(0),1-2*p);chain=[]
  while steps[i] is not None:chain.append(str(radii[i]));i=steps[i]
  chain.append(str(radii[i]));chain.reverse()
  rr.append({'radius':str(b),'one_e_outside_upper':str(up(p,10**12)),'both_inside_lower':str(dn(both,10**12)),'cutoff_path':chain})
  print('radius',b,'one outside <=',float(p),'both inside >=',float(both),'path',chain)
 # positive Coulomb pair retained after bare h0 bounds on both particles
 C=U-2*h0-nn;assert C>0
 pairs=[{'distance':str(r),'ground_close_pair_probability_upper':str(min(F(1),up(r*C,10**12)))}for r in map(F,['1/4','1/2','1'])]
 print('inverse distance expectation <=',float(C),'pair caps',[(r['distance'],float(F(r['ground_close_pair_probability_upper'])))for r in pairs])
 out.append({'id':o['instance_id'],'center':center,'h0':str(h0),'trial_z':str(z),'trial_upper':str(U),'essential_lower':str(threshold),'ionization_margin':str(threshold-U),'coarse_rank_essential_lower':str(rank_essential),'coarse_rank_condition':U<rank_essential,'coarse_overlap_defect_nonwin':str(overlap_defect)if overlap_defect is not None else None,'radii':rr,'inverse_pair_mean_upper':str(C),'close_pair':pairs})
Path('rows.json').write_text(json.dumps(out,indent=2)+'\n')
