"""Exact transfer of new 3x3 Hubbard local certificate across audited QMBL rows."""
import sys,csv,json,hashlib,importlib.util
from pathlib import Path
from fractions import Fraction as F
HERE=Path(__file__).parent
PREV=HERE.parent/'qmbl_density_transfer'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def load_previous():
 p=PREV/'transfer.py'
 assert sha(p)=='3c44c88e143f983e90f40df6aaca842f2962a7476d2d3ef924642de6f55bfc76'
 assert sha(PREV/'inputs.json')=='00fcf082f1fa9ce1b4b6db9a855d82feee9ebbb772fb4c3ded7043866a1e9caf'
 assert sha(PREV/'bounds.csv')=='e541b27ae88450812e749e3a55a5d503a189fe404a0c7ccb37c125caa6911f42'
 spec=importlib.util.spec_from_file_location('previous_transfer',p)
 mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
 return mod
def make_diff():
 mod=load_previous()
 mod.C.append(mod.candidate('Hubbard','weighted_3x3_new',(3,3),[F(172124,100000),F(63938,100000)],
 [F(x,100000) for x in [238882,572126,1555968]], [F(x,100000) for x in [53544,109636,345726]],F(-1453800,100000),6,'square'))
 rows=json.loads((PREV/'inputs.json').read_text())
 old={r['instance']:r for r in csv.DictReader((PREV/'bounds.csv').open())}
 result=mod.make_table([r for r in rows if r['id'].startswith('Hubbard/')])
 out=[]
 for r in result:
  a=old[r['instance']]
  if r['status'].startswith('excluded') or not a['lower_site']:continue
  lo,lo0=F(r['lower_site']),F(a['lower_site'])
  if lo<=lo0:continue
  assert r['winner']=='weighted_3x3_new'
  out.append({**r,'prior_lower_site':str(lo0),'improvement_site':str(lo-lo0),'prior_winner':a['winner']})
 return out
if __name__=='__main__':
 rows=make_diff()
 with (HERE/'improvements.csv').open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
 print(len(rows),'improved Hubbard rows')

