from fractions import Fraction as F
import json,sys,hashlib
from pathlib import Path
D=json.loads(Path('anchors.json').read_text());C={2:F('1106103066708001/1000000000000000'),3:F('898334428208/1000000000000')}
PI=F('3.141592653589793238462643383279')
M={}
for r in D['majorants']:M.setdefault((r['d'],F(r['R'])),[]).append(r)
def ceil(x):return F(-((-x.numerator*10**12)//x.denominator),10**12)
def cap(r,d,R,m):
 delta=C[d]-F(r['c']);assert delta>=0
 best=F(1,m);kind='Markov';selected=None
 for w in M[d,R]:
  I=F(w['inflation_upper']);v=F(w['factor'])*delta
  if m<=I:continue
  ans=ceil(v/(v+(m/I-1)**2))
  if ans<best:best=ans;kind=w['kind'];selected=w
 return kind,best
def finite_geom(d,r,R,m):
 parts=r['id'].split('/')[-1].split('_')
 N=int(parts[1]);lattice=parts[0]
 if d==2:inj=lattice in ('square','triangular')and 4*R*R<PI*N
 else:inj=lattice in ('sc','bcc','fcc')and 8*R**3<4*PI*N/3
 if not inj:return 'nontransfer'
 if m*R**d>N:return 'above_N'
 return 'ok'
res=[]
for d,rr,scope in [(2,D['planar']['finite'],'finite'),(2,D['planar']['tdl'],'TDL'),(2,[dict(rs='infty',c='1.106102586708')],'dilute'),(3,[r for r in D['spatial'] if 'id'in r],'finite'),(3,[r for r in D['spatial']if 'id'not in r and r['rs']!='infty'],'TDL'),(3,[r for r in D['spatial']if r.get('rs')=='infty' and 'id'not in r],'dilute')]:
 for r in rr:
  id=r.get('id')or f"{scope}:{d}:{r['rs']}:{r.get('pol','-')}"
  for D0,R in M:
   if d!=D0:continue
   for m in [2,3,4,5,6,8]:
    state=finite_geom(d,r,R,m)if scope=='finite'else 'ok'
    if state!='ok':res.append([id,str(R),m,state,None]);continue
    kind,bound=cap(r,d,R,m);res.append([id,str(R),m,kind,str(bound)])
from collections import Counter
counts=Counter((2 if (r[0].startswith('HEG2D/')or ':2:'in r[0])else 3,'finite'if r[0].startswith('HEG')else r[0].split(':')[0],r[3])for r in res)
print('counts',sorted(counts.items()),flush=True)
wins=[r for r in res if r[3] in ('radial','convolution')]
print('wins IDs',len(set(r[0]for r in wins if r[0].startswith('HEG2D/'))),len(set(r[0]for r in wins if r[0].startswith('HEG3D/'))),flush=True)
assert hashlib.sha256(json.dumps(res,separators=(',',':')).encode()).hexdigest()=='2c619577a1c510083f72fa59d901127dc49b8c66aa0adbf4054bebf614775958'
for name,selector in [('finite2',lambda r:r[0].startswith('HEG2D/')),('finite3',lambda r:r[0].startswith('HEG3D/')),('tdl2',lambda r:not r[0].startswith('HEG') and ':2:'in r[0]),('tdl3',lambda r:not r[0].startswith('HEG') and ':3:'in r[0])]:
 selected=[r for r in wins if selector(r)]
 assert selected==json.loads(Path(name+'_wins.json').read_text())
 print(name,len(selected),'PASS')
print('full all-screen hash matched')
