import json,hashlib
from fractions import Fraction as F
from collections import Counter
from pathlib import Path
d=json.loads(Path('anchors.json').read_text())
C={2:F('1.106103066708001'),3:F('.898334428208')};pi=F('3.141592653589793238462643383279')
def up(x):
 return F(-((-10**12*x.numerator)//x.denominator),10**12)
def calc(r,d,R,M,draw):
 N=int(r['id'].split('_')[1]) if 'id' in r else None
 if N:
  lat=r['id'].split('/')[1].split('_')[0]
  valid=(lat in ('square','triangular')and 4*R**2<pi*N) if d==2 else (lat in ('sc','fcc','bcc')and 8*R**3<4*pi*N/3)
  if not valid:return 'nontransfer',None
  if M*R**d>N:return 'above_N',None
 reserve=C[d]-F(r['c']);assert reserve>=0
 kind='Markov';bound=F(1,M)
 for w in draw:
  I=F(w['inflation_upper'])
  if M<=I:continue
  W=reserve*F(w['factor'])*I*I
  p=up(W/(W+(M-I)**2))
  if p<bound:kind=w['kind'];bound=p
 return kind,str(bound)
res=[]
for dim,rr,scope in [(2,d['planar']['finite'],'finite'),(2,d['planar']['tdl'],'TDL'),(2,[{'rs':'infty','c':'1.106102586708'}],'dilute'),(3,[r for r in d['spatial'] if 'id' in r],'finite'),(3,[r for r in d['spatial'] if 'id'not in r and r['rs']!='infty'],'TDL'),(3,[r for r in d['spatial']if 'id' not in r and r['rs']=='infty'],'dilute')]:
 for r in rr:
  id=r.get('id') or f"{scope}:{dim}:{r['rs']}:{r.get('pol','-')}"
  for R in (2,3,4,5,6,8,10,15,20,30,50,100):
   draw=[w for w in d['majorants'] if w['d']==dim and F(w['R'])==R]
   for M in (2,3,4,5,6,8):
    kind,bound=calc(r,dim,R,M,draw)
    res.append([id,str(R),M,kind,bound])
def sha(x):return hashlib.sha256(json.dumps(x,separators=(',',':')).encode()).hexdigest()
assert sha(res)=='2c619577a1c510083f72fa59d901127dc49b8c66aa0adbf4054bebf614775958'
print('all',len(res),sha(res))
print(Counter((x[0].split('/')[0] if x[0].startswith('HEG') else ':'.join(x[0].split(':')[:2]),x[3]) for x in res))
wins=[r for r in res if r[3] in ('radial','convolution')]
for name,pred in [('finite2',lambda r:r[0].startswith('HEG2D/')),('finite3',lambda r:r[0].startswith('HEG3D/')),('tdl2',lambda r:not r[0].startswith('HEG') and ':2:'in r[0]),('tdl3',lambda r:not r[0].startswith('HEG') and ':3:'in r[0])]:
 z=[r for r in wins if pred(r)];assert z==json.loads(Path(name+'_wins.json').read_text());print(name,len(z),sha(z))
# verify concentration constants directly
from math import isqrt
def su(x):
 S=10**12
 x=F(x);return F(isqrt(x.numerator*S*S//x.denominator)+1,S)
assert 4*su(2)/(pi*F(1,4)**3)<116
assert 9*su(3)/(pi*F(3,20)**3)<1471
assert 2-F('1.106103066708001')*su(2)>F('.43')
assert 3-2*F('.898334428208')*F('1.08')>F('1.05')
assert 2*4/(pi*F('.43'))<6
assert 2*F(3,2)**2/F('1.05')<F('4.29')
print('uniform gamma and tail constants PASS')
