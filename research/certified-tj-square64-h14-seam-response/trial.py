from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path
M=json.loads(Path('pair_matrices.json').read_text());expected=json.loads(Path('trial_rows.json').read_text());out=[]
for orient in ('H','V'):
 r=[next(x for x in M if x['orient']==orient and x['h2']==h)for h in (2,2,2,0)]
 own={}
 for i in range(4):
  ox,oy=(0,2*i)if orient=='H'else (4*(i%2),4*(i//2))
  for s,(x,y)in enumerate(r[i]['pos']):
   p=(ox+x,oy+y);assert p not in own;own[p]=(i,s)
 assert len(own)==64
 seam=[];inside=[]
 for p,(i,a)in own.items():
  for dx,dy in [(1,0),(0,1)]:
   q=((p[0]+dx)%8,(p[1]+dy)%8);j,b=own[q]
   if i==j:inside.append((i,tuple(sorted((a,b)))))
   else:seam.append((i,a,j,b))
 assert len(inside)==96 and len(seam)==32
 assert set(inside)=={(i,tuple(e))for i in range(4)for e in r[i]['E']}
 expect=next(x for x in expected if x['orientation']==orient);q=expect['coef'];v=[[expect['scale'],z]for z in q]
 def xf(M,u):return sum(int(M[i][j])*u[i]*u[j]for i in range(2)for j in range(2))
 norm=[xf(z['G'],u)for z,u in zip(r,v)]
 E=sum(F(xf(z['H'],u),10*n)for z,u,n in zip(r,v,norm));density=[[F(xf(m,u),n)for m in z['D']]for z,u,n in zip(r,v,norm)]
 E-=F(1,20)*sum(density[i][a]*density[j][b]for i,a,j,b in seam)
 A=(E+56+F(194,20))/F(19,10)
 print('exact full product + all outer exchange PASS',orient,float(E),float(A),flush=True)
 out.append(dict(orientation=orient,coef=q,scale=10**8,E=str(E),A=str(A),norm=list(map(str,norm)),density=[list(map(str,d))for d in density],inside=len(inside),outside=len(seam)))
assert out==expected
