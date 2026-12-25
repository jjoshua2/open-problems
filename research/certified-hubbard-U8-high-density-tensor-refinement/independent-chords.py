import json,hashlib
from pathlib import Path
from fractions import Fraction as F
from math import ceil
p=Path('qmbl_U8_boundary_gate');r=json.loads((p/'tensor_8_54_45_relax_second_all_krylov.certified.json').read_text());v=F(int(r['num']),24*int(r['norm']));assert ceil(v*10**9)==-813346110
u=F(-81334611,10**8);h=F(-12189,25000);x=json.loads((p/'sources.json').read_text())
for y in x['official']:
 raw=y['source'].encode();j=json.loads(raw,parse_float=F);assert hashlib.sha1(f'blob {len(raw)}\0'.encode()+raw).hexdigest()==y['pin']==y['current'];assert j['params']=={'U':8,'n':F(y['d'])} and j['boundary']=='TDL' and j['n_sites']=='inf' and j['model']=='Hubbard' and j['lattice']=='square'
for row in json.loads((p/'registry_rows.json').read_text()):
 n=F(row['density']);L=120;W=(1-n)*4*L;assert W.denominator==1;W=int(W)
 assert L%6==W%4==0 and L*W%24==0
 nup=L*W//24*9+L*(L-W)//2;assert F(2*nup,L*L)==n
 ch=(W*u+(L-W)*h)/L;assert ch==F(row['new_upper']) and F(row['prior_upper'])-ch==F(row['gain'])>0
 print('PASS',n,'120-square slab width',W,'Nup=Ndown',nup,'upper',ch,'gain',row['gain'])
