"""Direct finite Hubbard proof map + exact selective PH attractive transfer; no new solve."""
from pathlib import Path
from fractions import Fraction as F
import json,csv
P=Path(__file__).resolve().parent
meta={x['id']:x for x in json.loads((P/'official_metadata.json').read_text())}
prior={
'Hubbard/square_64_P_32_6':F(-204649,250000),
'Hubbard/square_64_P_32_4':F(-10731,10000),
'Hubbard/square_64_P_32_2':F(-331901,250000),
'Hubbard/square_64_P_32_-4':F(-30731,10000),
'Hubbard/square_64_P_28_-4':F(-28231,10000),
'Hubbard/square_64_P_25_-4':F(-6589,2500),
'Hubbard/square_64_P_28_-2':F(-550651,250000)
}
rows=[]
for id,r in sorted(meta.items()):
 assert r['n_sites']==64 and r['lattice']=='square' and r['boundary']=='P'
 U,nf=r['params']['U'],r['params']['Nf'];absU=abs(U);assert absU in (2,4,6)
 path=P/f'U{absU}_exact.json'
 if not path.exists():continue
 a=json.loads(path.read_text());base=F(a['decimal']);assert base<=F(a['lower'])<base+F(1,10**6)
 if U<0:
  # H(+u) down-spin PH = H(-u) + u Nup. Balanced repulsive sector is lower
  # than or equal to any half-filled magnetization by SU(2) multiplet ladder.
  assert 0<=nf<=64;shift=-F(absU*nf,64);lo=base+shift
 else:
  assert nf==32;shift=F(0);lo=base
 old=prior[id];ref=[x for x in r['rows'] if x.get('bound_type')=='exact' and x.get('energy') is not None] or [x for x in r['rows'] if x.get('energy') is not None]
 ref=min(ref,key=lambda x:x['energy']);e=F(str(ref['energy']))/64
 assert lo<e, (id,lo,e)
 rec=dict(instance=id,N_up=nf,N_down=nf,U=U,boundary='P',geometry='8x8',proof='direct-ext36-ph' if U>0 else 'PH-from-direct-ext36-ph',base_lower_site=str(base),shift_site=str(shift),lower_site=str(lo),lower_total=str(lo*64),old_lower_site=str(old),gain_site=float(lo-old),lower_decimal=float(lo),improved=lo>old,listed_site=float(e),listed_ref=ref['reference'],listed_method=ref['method'],source_blob_sha=r['sha'],proof_json=path.name)
 rows.append(rec)
for r in rows:print(r['instance'],r['lower_site'],r['gain_site'],r['proof'])
if rows:
 with (P/'bounds.csv').open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
