import json
from pathlib import Path
from fractions import Fraction as F
for tag,r in [('05','0.5'),('01','0.1')]:
 a=json.loads(Path(f'log{tag}.txt').read_text().strip().splitlines()[-1])
 s=Path(f'combined_contraction{tag}.txt').read_text().splitlines()
 n,Z,T=map(int,s[0].split());v=dict(x.split()for x in s[1:])
 assert n==12257 and str(Z)==a['Z'] and str(T)==a['T'] and v==a['V']
 assert a['cross']==1408 and a['internal']==316 and len(v)==75
 old=Path('old_contraction.txt' if tag=='05' else 'old_contraction01.txt').read_bytes()
 assert old==Path(f'../qmbl_heg2d_cid_clean/n18_c64/contraction{r}.txt').read_bytes()
 def ends(file):
  lines=Path(file).read_text().splitlines()
  return [F(x) for x in lines[-1].split()[4:6]]
 oldlo,oldhi=ends(f'old_interval{tag}.log')
 newlo,newhi=ends(f'interval{tag}.log')
 assert newhi<oldlo and F(a['upper'])<oldlo and newlo<=newhi<=F(a['upper']) and F(a['lower'])<=newhi
 print(tag,'all75 shell integers, old-old exact byte replay, independent directed old/new intervals',oldlo,oldhi,newlo,newhi,'gain',oldlo-newhi)
