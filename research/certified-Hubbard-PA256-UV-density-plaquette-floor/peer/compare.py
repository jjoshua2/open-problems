from pathlib import Path
import json,hashlib
from fractions import Fraction as F
p=Path('../Hubbard-PA256-UV-author')
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
assert sha(Path('INDEPENDENT.sha256'))=='7b07f8367709058f3cfd3bd7416014eaef6455f10fcb2959bd9e23ae1649fbf6'
for file,h in [('FINAL.sha256','c893dd89db594cefb421240ec89cb049c704481a9db41a3c229fc10e667241ea'),('CANDIDATE.sha256','6e70f5f5fecf7d5da27d07d5c67b2aa8a95f19a98e39bfb32261ea4d0c7803b8'),('SOURCE.sha256','04a4bee730c2a235af9bcb23be90279299d1e8021575ca274946909d5b07ebf2')]:
 assert sha(p/file)==h
 for line in (p/file).read_text().splitlines():
  v,f=line.split(maxsplit=1);assert sha(p/f)==v
a=json.load(open(p/'result.json'));b=json.load(open('independent-result.json'))
keys={'source':'source','parent_source':'parent','parent_total_lower':'L','free_total_lower':'F','free_total_upper':'F_upper','C':'C','dmax':'Dmax','dstar':'dstar','raw_lower_total':'raw_total','convex_crosscheck_total':'convex_check','lower_total':'lower_total','lower_per_site':'lower_per_site','control_total':'control_total','parent_only_crude':'crude_parent_total','parent_only_W_nonnegative':'trivial_parent_total','gain_per_site':'gain_per_site'}
for x,y in keys.items():
 if x in ('source','parent_source'):assert a[x]==b[y]
 else:assert F(a[x])==F(b[y]),x
assert a['verdict']=='PASS' and b['primary_pass'] and F(a['primary_gate'])==F(1,40)
print('author counts',a['counts'])
print('independent counts',{k:b[k]for k in ('patches','site_incidences','pair_incidences','NN','NNN','occupancy_patterns')})
print('FULL PASS',len(keys),'exact values match')
