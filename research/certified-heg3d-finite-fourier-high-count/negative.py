import json
from pathlib import Path
from fractions import Fraction as F
from collections import Counter
A=json.loads(Path('proposals.json').read_text())['a'];numeric=[]
for j in range(1,8):numeric+=json.loads(Path(f'numeric_positive{j}.json').read_text())
win={(x['id'],F(str(x['R'])),F(str(x['M']))) for x in numeric}
pi=F('3.141592653589793238462643383279')
counts=Counter();below=Counter()
for id,c in A:
 lat,N=id.split('/')[1].split('_')[:2];N=int(N)
 for R in map(F,['1','1.5','2','2.5','3','3.5','4','4.5','5','5.5','6']):
  for M in map(F,['1.25','1.5','1.75','2','2.5','3','4','5','6','8']):
   if lat not in ('sc','bcc','fcc'):state='unsupported'
   elif R**6>= {'sc':F(1,4),'bcc':F(3,16),'fcc':F(1,8)}[lat]**3*(4*pi*N*{'sc':1,'bcc':2,'fcc':4}[lat]/3)**2:state='noninjective'
   elif M*R**3>N:state='above_N'
   elif (id,R,M) in win:state='numeric strict'
   else:state='numeric nonwin'
   counts[state]+=1
   if M<5:below[state]+=1
print(counts,below);assert counts['numeric strict']==len(win)
