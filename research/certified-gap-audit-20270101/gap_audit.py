#!/usr/bin/env python3
"""Read pinned audited registry snapshot; exact gaps and non-certifying nominal comparisons."""
import argparse,csv,re,collections,hashlib
from fractions import Fraction as F
from pathlib import Path

def blob(p):
 b=p.read_bytes();return hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
def main():
 a=argparse.ArgumentParser();a.add_argument('index',type=Path);a.add_argument('--output',type=Path,default=Path('gap-audit.csv'));args=a.parse_args();root=args.index
 lower=root/'BEST_CERTIFIED_LOWER_BOUNDS.csv';upper=root/'CERTIFIED_FINITE_VARIATIONAL_UPPERS.md';progress=root/'data/progress.csv'
 expected={lower:'2714dba2f0862939cb65dfa9b79698cc30127ca6',upper:'d907cdefd09b23dedc2cb5edcf596e327dd055c9',progress:'fac5fd5f2f6fbaf105560c7a5308a90254aefaca'}
 for p,d in expected.items():assert blob(p)==d,(p.name,blob(p),d)
 lrows=list(csv.DictReader(lower.open()));L={r['instance']:r for r in lrows};assert len(L)==len(lrows)==1868
 pat=re.compile(r'^\s*([-+]?(?:\d+/\d+|(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?))');U={};upperhist=0
 for ln,line in enumerate(upper.read_text().splitlines(),1):
  if not line.startswith('|'):continue
  f=[x.strip() for x in line.split('|')[1:-1]];i=f[0].replace('`','').split()[0] if f and f[0] else ''
  if i not in L:continue
  assert len(f) in (3,4,5,6),(ln,len(f))
  txt=(f[1] if len(f)==3 else f[2]).replace('−','-').replace('`','').strip();m=pat.match(txt);assert m,(ln,txt)
  u=F(m[1]);lo=F(L[i]['storage_total_lower_exact']);assert u>=lo,(i,ln,u,lo)
  upperhist+=1
  if i not in U or u<U[i][0]:U[i]=(u,ln)
 assert len(U)==646
 P=list(csv.DictReader(progress.open()));P={r['instance_id']:r for r in P};assert len(P)==1474
 out=[];bands=collections.Counter();fam=collections.defaultdict(collections.Counter)
 for i,x in sorted(L.items()):
  l=F(x['storage_total_lower_exact']);phys=F(x['physical_lower_exact']);factor=F(x['storage_per_physical_factor']);assert phys*factor==l
  model=i.split('/')[0];f=fam[model];f['catalogue']+=1;d=dict(instance_id=i,family=model,lower_raw_total=str(l),lower_physical_registry_units=str(phys),storage_per_physical_factor=str(factor),lower_method=x['proof_key'],explicit_upper='',upper_raw_total='',upper_registry_line='',certified_width_raw_total='',certified_relative_max_exact='',certified_relative_max_pct='',certified_class='no explicit upper',nominal_lower_in_comparator_units='',listed_nominal='',listed_sigma='',nominal_gap_exact='',nominal_gap_pct='',nominal_class='no listed estimate',open_target=int(i in P))
  if i in U:
   u,ln=U[i];w=u-l;d.update(explicit_upper='yes',upper_raw_total=str(u),upper_registry_line=ln,certified_width_raw_total=str(w));f['paired']+=1
   if l==u:r=F(0)
   elif (l>0 and u>0) or (l<0 and u<0):r=w/abs(u)
   else:r=None
   if r is None:d.update(certified_class='crosses or touches zero; no finite relative guarantee');bands['crosszero']+=1
   else:
    d.update(certified_relative_max_exact=str(r),certified_relative_max_pct=f'{float(r*100):.10g}',certified_class='within_10pct' if r<=F(1,10) else 'width_over_10pct')
    for k,v in [('within10',F(1,10)),('within1',F(1,100)),('within0.1',F(1,1000))]:
     if r<=v:bands[k]+=1;f[k]+=1
  if i in P and P[i]['listed_energy']:
   p=P[i];e=F(p['listed_energy']);nlo=phys
   # Holstein ledger physical field is TOTAL, listed cohort is per lattice site.
   if model=='Holstein':nlo=l/int(i.split('/')[1].split('_')[1])
   # QDot2D physical registry uses effective Ha total, as its listed convention.
   d.update(nominal_lower_in_comparator_units=str(nlo),listed_nominal=str(e),listed_sigma=p['listed_sigma']);f['nominal']+=1;bands['nominal']+=1
   if e==0:d['nominal_class']='zero estimate; relative unavailable'
   else:
    g=(e-nlo)/abs(e);d.update(nominal_gap_exact=str(g),nominal_gap_pct=f'{float(g*100):.10g}')
    if g<0:d['nominal_class']='listed rounded/statistical value below certified lower';bands['nominal_negative']+=1
    elif g<=F(1,10):d['nominal_class']='within_10pct_nominal';bands['nominal_within10']+=1
    else:d['nominal_class']='over_10pct_nominal';bands['nominal_over10']+=1;f['nominal_over10']+=1
    if g>F(1,2):bands['nominal_over50']+=1;f['nominal_over50']+=1
  out.append(d)
 assert bands['within10']==205 and bands['within1']==97 and bands['within0.1']==78 and bands['crosszero']==100
 assert bands['nominal']==941 and bands['nominal_within10']==464 and bands['nominal_over10']==476 and bands['nominal_over50']==170 and bands['nominal_negative']==1
 with args.output.open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(out[0]),lineterminator='\n');w.writeheader();w.writerows(out)
 print('active',len(L),'upper rows',upperhist,'paired',len(U),'open',len(P),'counts',dict(bands));print('family', {k:dict(v) for k,v in sorted(fam.items())})
if __name__=='__main__':main()
