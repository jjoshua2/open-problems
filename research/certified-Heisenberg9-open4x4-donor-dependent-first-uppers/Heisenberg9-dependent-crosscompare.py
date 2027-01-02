import csv,hashlib,json,pathlib
from fractions import Fraction as F
P=pathlib.Path;stem='Heisenberg9-open4x4-donor-dependent-upper';a=P('/tmp')/(stem+'-LaneA-actual-20270102');b=P('/tmp')/(stem+'-LaneB-actual-20270102');R=P('/tmp')/(stem+'-root-native-20270102');c=P('/tmp')/(stem+'-common-source-20270102');H=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();read=lambda p:json.loads(p.read_bytes());canon=lambda x:(json.dumps(x,sort_keys=True,separators=(',',':'))+'\n').encode()
for p,l,f in [(a,'A','4c65d61c7e8d4d43545f80b8e4f86d30276da0fbc5a5fd4a8b851b24412d871f'),(b,'B','a39793039f895abb8ae85e9229a5250ad23b35599dfa08d6e6a4c7dc609a0758')]:
 m=p/'TARGET-FINAL.sha256';assert H(m)==f;ls=m.read_text().splitlines();assert len(ls)==67 and all(H(p/z.split('  ',1)[1])==z.split('  ',1)[0] for z in ls)
 assert read(R/l/'TARGET-DISPOSITION.json')['status']=='PASS'
ro=read(c/'ROSTER.json')['rows'];assert len(ro)==9
old=P('/tmp/Atom10-final-registry.md');assert H(old)=='8d8acaedc5dbf516d27c41117007cea40466dcd2f0bb8f4d83492aa506ad3255';ups={ln.split('|')[1].strip().strip('`') for ln in old.read_text().splitlines() if ln.startswith('|') and len(ln.split('|'))>=3}
ld={v['instance']:v for v in csv.DictReader((c/'CURRENT-LOWER.csv').open())};rows=[]
for i,z in enumerate(ro):
 x=read(a/f'ROW-{i}.json');y=read(b/f'ROW-{i}.json');assert set(x)==set(y) and all(x[k]==y[k] for k in x if k!='proof')
 n=x['N'];u=F(x['upper_physical']);total=F(x['upper_total']);l=F(x['active_lower']);assert x['id']==z['id'] not in ups and l==F(ld[z['id']]['physical_lower_exact']) and F(x['raw_lower'])==4*n*l==F(ld[z['id']]['storage_total_lower_exact']) and x['factor']==4*n and total==4*n*u and l<=u<0
 th=10*(F(-13,24)-u)/7;assert u<F(-13,24) and x['class_exclusion'] is True and F(x['thermal_sufficient'])==th
 rows.append(dict(id=x['id'],N=n,boundary=x['boundary'],lower=str(l),physical_upper=str(u),raw_upper=str(total),factor=4*n,source_git=x['source_git'],source_sha=x['source_sha'],class_floor='-13/24',all_ground_depth_at_least=3,thermal_sufficient=str(th),A_row_sha=H(a/f'ROW-{i}.json'),B_row_sha=H(b/f'ROW-{i}.json')))
res=dict(status='PASS',count=9,depth_count=9,rows=rows);P('/tmp/Heisenberg9-dependent-crosscomparison.json').write_bytes(canon(res))
append='\n\n## 2027-01-02 — nine independently certified open-plaquette-donor square Heisenberg first uppers\n\nExact fixed product trial on ordinary square clusters, independently authenticated open 4×4 donor, residual 2×2 singlets and all zero-mean cross-edge proof. Nine first variational uppers; each also strictly excludes arbitrary two-producible ground-state mixtures. Distinct from existing sampled VMC owners.\n\n| Actual instance | Independent rigorous physical/site upper | QMBL raw total upper | Method / reporting scope | Existing certified lower | Proof |\n|---|---:|---:|---|---:|---|\n'
for v in rows:append+=f"| {v['id']} | {v['physical_upper']} | {v['raw_upper']} | Fixed independent 4×4 donor product + residual singlets; exact full graph; finite depth≥3 | {v['lower']} | [Proof](research/certified-Heisenberg9-open4x4-donor-dependent-first-uppers/RESULT.md) |\n"
P('/tmp/Heisenberg9-dependent-final-registry.md').write_bytes(old.read_bytes()+append.encode())
print('PASS',[(r['id'],float(F(r['physical_upper'])),float(F(r['thermal_sufficient']))) for r in rows])
