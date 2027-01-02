import csv, json, hashlib, pathlib
from fractions import Fraction as F
p=pathlib.Path('/tmp')
dirs=[p/f'HEG3D-four-production-recovery-Lane{l}-actual-20270102' for l in 'AB']
lower={r['instance']:r for r in csv.DictReader((p/'HEG3D-four-production-recovery-common-source-20270102/CURRENT-LOWER.csv').open())}
up=(p/'Shastry64-poly-final-registry.md').read_text()
def sha(b):return hashlib.sha256(b).hexdigest()
out=[]
for i in range(4):
 rows=[json.loads((d/f'ROW-{i}.json').read_bytes()) for d in dirs]
 a,b=rows
 key=a['id']; n=a['N']; lr=lower[key]; assert key not in up
 for k in ['id','N','N_dn','N_up','rs','lattice','boundary','twist','source_git','source_sha','factor','active_lower','raw_lower','upper_physical','upper_total','negative','status']:
  assert a[k]==b[k],k
 assert F(lr['physical_lower_exact'])==F(a['active_lower']) and F(lr['storage_total_lower_exact'])==F(a['raw_lower']) and int(lr['storage_per_physical_factor'])==n==a['factor']
 intervals=[list(map(F,r['proof']['U_physical_interval'])) for r in rows]
 for r,iv in zip(rows,intervals):
  assert [z*n for z in iv]==list(map(F,r['proof']['U_total_interval']))
  assert F(r['active_lower'])<=iv[0]<=iv[1]<=F(r['upper_physical'])
  assert F(r['upper_physical'])*n==F(r['upper_total'])
 assert max(iv[0] for iv in intervals)<=min(iv[1] for iv in intervals)
 hull=max(iv[1] for iv in intervals)-min(iv[0] for iv in intervals)
 out.append(dict(id=key,N=n,physical_lower=a['active_lower'],raw_lower=a['raw_lower'],physical_upper=a['upper_physical'],raw_upper=a['upper_total'],negative=a['negative'],hull=str(hull),hull_float=float(hull),intervals=[[str(x) for x in iv] for iv in intervals],row_shas=[sha((d/f'ROW-{i}.json').read_bytes()) for d in dirs]))
assert sum(r['negative'] for r in out)==2
pout=p/'HEG4-production-crosscomparison.json';pout.write_text(json.dumps({'status':'PASS','rows':out,'upper_prior_sha256':sha(up.encode()),'lower_csv_sha256':sha((p/'HEG3D-four-production-recovery-common-source-20270102/CURRENT-LOWER.csv').read_bytes())},indent=2)+'\n')
print(sha(pout.read_bytes()))
for r in out:print(r['id'],float(F(r['physical_lower'])),float(F(r['physical_upper'])),r['hull_float'])
