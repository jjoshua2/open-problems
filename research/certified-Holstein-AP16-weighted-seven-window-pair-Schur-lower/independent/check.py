import json,hashlib
from pathlib import Path
from fractions import Fraction as F
p=Path('/tmp/ap16_weighted_seven_pair')
a=json.load(open(p/'certificate.json'));c=json.load(open(p/'census.json'))
z=Path('audit.log').read_text().splitlines()
for n,(src,ce) in enumerate(zip(a['sectors'],c['sectors']),1):
 row=next(l.split() for l in z if l.startswith(f'census {n} '))
 assert list(map(int,row[2:]))==[ce['P'],ce['QcCountOrLower'],ce['EPPDirected'],ce['EPQDirected']]
 m=next(l.split() for l in z if l.startswith(f'matching {n} '))
 assert int(m[2])==src['pairs']
 data=(p/f'matching-n{n}.tsv').read_bytes();assert hashlib.sha256(data.split(b'\n',1)[1]).hexdigest()==src['matchingSHA']
 if n<3:
  assert list(map(int,m[3:]))==src['pairCounts']
  assert hashlib.sha256((p/f'witness-n{n}.txt').read_bytes()).hexdigest()==src['witnessSHA']
  r=next(l.split() for l in z if l.startswith(f'rows {n} '))
  bad,margin,den,bad14,mar14,den14=map(int,r[2:])
  assert bad==src['badRows']==bad14==0 and margin==int(src['minScaledMargin']) and den==int(src['denominator'])
  assert F(mar14,den14)>=F(margin,den)>0
  print('n',n,'full witness rows PASS exact at 1e12 and 1e14; tighter margin',mar14,'/',den14,'approx',float(F(mar14,den14)))
 else:
  assert src['status']=='fixed-CG-nonwin' and not (p/'witness-n3.txt').exists()
  log=(p/'proof.log').read_text();assert 'CG nonpositive direction n3 step 16 den -4.42941e+06' in log
assert not a['allPassed']
print('n3 fixed CG stop preserved, no witness or lambda proof; overall target NONWIN')
