"""Map certified finite witness results to exact QMBL instance IDs and prior lower comparison."""
from fractions import Fraction as F
from pathlib import Path
import json,csv,re
p=Path(__file__).resolve().parent;q=p.parent/'lts_hubbard_coupling_transfer'
inp={r['id']:r for r in json.loads((q/'inputs.json').read_text())}
prior=json.loads((q/'prior_registry.json').read_text())
local={r['instance']:r for r in csv.DictReader((q/'local_transfer_all.csv').open())}
rows=[]
for path in sorted(p.glob('*.exact.json')):
 m=re.search(r'L(\d+)_U(\d+)_nf(\d+)',path.name);assert m
 L,U,nf=map(int,m.groups());i=f'Hubbard/square_{L*L}_P_{nf}_{U}'
 r=inp[i];assert r['n']==L*L and r['boundary']=='P' and r['params']['U']==U and r['params']['Nf']==nf
 v=json.loads(path.read_text());lo=F(v['decimal']);assert lo<=F(v['lower'])<lo+F(1,10**6);cal=r['listed_exact'] is not None and r['listed_exact']['s'] is None
 old=F(prior[i]['rational']) if i in prior else F(local[i]['elementary_lower'])
 if i=='Hubbard/square_64_P_28_8':old=max(old,F(-33891,40000))
 newlocal=F(local[i]['lower_site']);ref=r['listed_exact'] or r['listed_variational'] or r['listed_best'];assert lo<=F(str(ref['e']))/(L*L)
 replay=path.with_name(path.name.replace('.exact.json','.replay.json'));fresh=replay.exists() and json.loads(replay.read_text())==v
 rows.append(dict(instance=i,L=L,N_up=nf,N_down=nf,U=U,lower_site=str(lo),lower_site_decimal=float(lo),lower_total=str(lo*L*L),raw_lower=v['lower'],prior_lower=str(old),local_transfer_lower=str(newlocal),gain_over_old=float(lo-old),gain_over_transfer=float(lo-max(old,newlocal)),status='calibration' if cal else ('stronger-old' if i in prior else 'new'),independent_replay=fresh,listed_energy_site=ref['e']/(L*L),listed_method=ref['method'],listed_sigma_site=None if ref['s'] is None else ref['s']/(L*L),source=r['source'],source_blob_sha=r['sha'],witness=path.name.replace('.exact.json','.npz'),proof=path.name))
with (p/'finite_bounds.csv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
for r in rows:print(r['instance'],r['lower_site'],r['status'],r['gain_over_old'],r['independent_replay'])
