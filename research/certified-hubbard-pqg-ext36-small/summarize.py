from pathlib import Path
from fractions import Fraction as F
import json,csv
P=Path(__file__).resolve().parent
meta=json.loads((P/'official_metadata.json').read_text())
prior={(4,2):F(-594419,500000),(6,8):F(-140531,250000),(6,6):F(-693513,1000000)}
rows=[]
for r in meta:
 L=int(r['n_sites']**.5);U=r['params']['U'];nf=r['params']['Nf'];assert L*L==r['n_sites'] and nf*2==L*L and r['boundary']=='P' and r['lattice']=='square'
 tag=f'L{L}_U{U}';p=P/(tag+'_exact.json')
 if not p.exists():continue
 cert=json.loads(p.read_text());lo=F(cert['decimal']);assert lo<=F(cert['lower'])<lo+F(1,10**6)
 screen=json.loads((P/(tag+'_screen.json')).read_text())
 ref=min((y for y in r['rows'] if y['bound_type']=='exact'),key=lambda x:x['energy']);assert ref['sigma'] is not None
 v=F(str(ref['energy']))/(L*L);old=prior[L,U];assert lo<v
 rows.append(dict(instance=r['id'],L=L,N_up=nf,N_down=nf,U=U,boundary='P',lower_site=str(lo),lower_total=str(lo*L*L),raw_lower=cert['lower'],previous_site=str(old),gain_site=float(lo-old),improved=lo>old,listed_site=float(v),listed_sigma_site=ref['sigma']/(L*L),listed_method=ref['method'],source_blob_sha=r['sha'],witness=f'{tag}_{screen["best_step"]}.npz',proof_json=p.name))
for r in rows:print(r['instance'],r['lower_site'],r['gain_site'],r['improved'])
if rows:
 with (P/'bounds.csv').open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
