import json
from pathlib import Path
from fractions import Fraction as F
def ends(file):
 return [F(x) for x in Path(file).read_text().splitlines()[-1].split()[4:6]]
for tag,log,rs,n0 in [('1','exact1.log','1',256),('05','exact05.log','05',256),('double1','double1.log','1',128),('quad1','quad1.log','1',128)]:
 a=json.loads(Path(log).read_text().strip().splitlines()[-1]);s=Path(f'combined_contraction{tag}.txt').read_text().splitlines();n,Z,T=map(int,s[0].split());v=dict(x.split()for x in s[1:])
 assert n==12001+n0 and str(Z)==a['Z'] and str(T)==a['T'] and v==a['V'] and len(v)==29
 assert Path(f'old_contraction{rs}.txt').read_bytes()==Path(f'../qmbl_sc_cid38_54_clean/n38_c14_12k/contraction{rs}.txt').read_bytes()
 old=ends(f'old_interval{rs}.log');new=ends(f'interval{tag}.log')
 assert new[1]<old[0] and F(a['upper'])<old[0] and new[1]<=F(a['upper'])
 print(tag,'all29 shell integers, prior contraction identical, independent directed old/new',*old,*new,'gain',old[0]-new[1])
