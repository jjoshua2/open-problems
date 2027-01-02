from pathlib import Path
from fractions import Fraction as F
import csv,json,hashlib
p=Path('/tmp');d=[p/f'tJ3-lexical-fixture-binding-Lane{l}-actual-20270102' for l in 'AB']
def H(b):return hashlib.sha256(b).hexdigest()
pri=p/'HEG4-production-final-registry.md';low=p/'tJ3-lexical-fixture-binding-common-source-20270102/CURRENT-LOWER.csv'
assert H(pri.read_bytes())=='ebff4f8bf5b5af0a7a089e43e1acf8b76b5011cde2bf2ee457c9c7d314d25b51'
assert H(low.read_bytes())=='5acffc68cacad2473d279604d0adf77eb469b8caa732a7dcb2414e1d0866ac61'
ld={r['instance']:r for r in csv.DictReader(low.open())}
s=pri.read_text();out=[]
for i in range(3):
 a,b=[json.loads((q/f'ROW-{i}.json').read_bytes()) for q in d]
 assert {k:v for k,v in a.items() if k!='proof'}=={k:v for k,v in b.items() if k!='proof'};n=a['N'];k=a['id'];lr=ld[k]
 assert k not in s and n==a['factor']==int(lr['storage_per_physical_factor'])
 assert F(lr['physical_lower_exact'])==F(a['active_lower']) and F(lr['storage_total_lower_exact'])==F(a['raw_lower'])
 assert F(a['upper_physical'])*n==F(a['upper_total']) and F(a['active_lower'])<=F(a['upper_physical'])<0 and a['negative']
 j=F(a['proof']['Jlower']);assert j==F(b['proof']['Jlower'])==min(F(a['J']),F(a['proof']['Jbinary']))==min(F(b['J']),F(b['proof']['Jbinary']))
 assert -j*(a['singlet_count']+F(a['occupied_cross_count'],4))==F(a['upper_total'])
 for l,q,raw in zip('AB',d,(a,b)):
  t=json.loads((q/'TARGET.json').read_text())['rows'][i]
  assert H((q/f'ROW-{i}.json').read_bytes())==t['row_sha'] and t['upper_total']==a['upper_total'] and t['upper_physical']==a['upper_physical'] and t['id']==k
 out.append(dict(id=k,N=n,Jlower=str(j),matching=a['matching'],occupied_cross_count=a['occupied_cross_count'],singlet_count=a['singlet_count'],upper_physical=a['upper_physical'],upper_total=a['upper_total'],lower_physical=a['active_lower'],lower_total=a['raw_lower'],row_sha=[H((q/f'ROW-{i}.json').read_bytes()) for q in d]))
r=p/'tJ3-lexical-fixture-binding-crosscomparison.json';r.write_text(json.dumps({'status':'PASS','coverage_added':3,'rows':out},sort_keys=True,indent=2)+'\n');print(H(r.read_bytes()))
