from pathlib import Path
from fractions import Fraction as F
import json,csv
P=Path(__file__).resolve().parent
base={4:F(-582909,500000),6:F(-237739,250000),8:F(-55207,75000)}
rows={int(q['params']['U']):q for q in json.loads((P/'official_metadata.json').read_text())}
out=[]
for U,b in base.items():
 f=P/f'U{U}_exact.json'
 if not f.exists():continue
 d=json.loads(f.read_text());s=json.loads((P/f'U{U}_screen.json').read_text())
 z=F(d['decimal']);raw=F(d['lower']);assert z<=raw<z+F(1,1000000)
 q=rows[U];r=q['listed_exact']
 assert q['n']==100 and q['boundary']=='P' and q['params']['Nf']==50
 out.append(dict(instance=q['id'],L=10,N_up=50,N_down=50,U=U,boundary='P',lower_site=str(z),lower_total=str(z*100),raw_lower=str(raw),previous_site=str(b),gain_site=float(z-b),improved=z>b,listed_site=r['e']/100,listed_sigma_site=r['s']/100,listed_method=r['method'],source_blob_sha=q['sha'],witness=f'U{U}_{s["best_step"]}.npz',proof_json=f.name))
if out:
 with (P/'bounds.csv').open('w') as f:
  w=csv.DictWriter(f,fieldnames=list(out[0]));w.writeheader();w.writerows(out)
 for r in out:print(r)
