from fractions import Fraction as F
from math import factorial
from itertools import product
import json,sympy as S
O=json.load(open('rows.json'));D=json.load(open('inputs.json'));t=S.Symbol('t')
def exneg(x):
 y=sum(x**k/F(factorial(k)) for k in range(121));tail=x**121/F(factorial(121))/(1-x/122)
 return 1/(y+tail),1/y
def tail(k,r,Z):
 a=sum(F(factorial(k),factorial(k-j)*(2*Z)**(j+1))*r**(k-j) for j in range(k+1))
 return tuple(a*q for q in exneg(2*Z*r))
def interval(k,a,b,Z):
 x,y=tail(k,a,Z),tail(k,b,Z);return x[0]-y[1],x[1]-y[0]
def integ(p):
 return sum(F(c)/F(k[0]+1) for k,c in S.Poly(S.expand(p),t).terms())
def center(Z,m,w):
 a,b,B=map(F,[w['a'],w['b'],w['outer']]);k=w['k'];d=a-b
 J2,J3,J4=[interval(i,b,a,Z) for i in (2,3,4)]
 norm=F(1,4*Z**3)-tail(2,b,Z)[1]+(a*a*J2[0]-2*a*J3[1]+J4[0])/d**2
 eps=J2[1]/(2*d*d*norm);fraction=norm*4*Z**3
 assert F(w['core']['eps'])>=eps and F(w['core']['norm_fraction_lower'])<=fraction
 core=-Z*Z+2*eps+F(5*Z,8)/fraction**2
 # alternate normalized t∈[0,1] polynomial; radial factor (B-a)^(k+1) cancels
 d=B-a;r=a+d*t;f=t*(1-t)**k
 N=d*integ(r*r*f*f);T=integ(r*r*S.diff(f,t)**2)/(2*d*N);ang=d*integ(f*f)/N;V=-(Z-2)*d*integ(r*f*f)/N
 cum=sum(c*t**(k0[0]+1)/(k0[0]+1) for k0,c in S.Poly(S.expand(r*r*f*f),t).terms())*d
 J=2*d*integ(r*f*f*cum)/N**2
 assert F(w['valence']['kinetic_s'])==T and F(w['valence']['angular_p'])==ang and F(w['valence']['effective_nuclear'])==V and F(w['valence']['monopole_pair'])==J
 E=core+m*(T+V)+max(0,m-2)*ang+F(m*(m-1),2)*J
 assert E<=F(w['energy_upper']);return E
def shell(Z,n):
 l=[-F(Z*Z,2*k*k) for k in range(1,5) for _ in range(k*k)]
 return sum(l[:n])
for row in O:
 R=F(row['id'].split('-R')[1].split('_')[0]);U=F(row['U']);assert center(8,5,row['trial']['O'])+center(4,2,row['trial']['Be'])<=U
 for q in row['regions']:
  a,b,A,B=map(F,[q['ra'],q['rb'],q['innerA'],q['innerB']]);N=12
  eps=F(22,7)**2/(8*min(a-A,b-B)**2);ext=max(8/A+4/(R-A),4/B+8/(R-B))
  fa=[None]*13;fb=[None]*13;count=0
  # all triples up/down counts by independent combinatorial loop
  for ua,ub,uo in product(range(8),repeat=3):
   if ua+ub+uo!=7:continue
   for da,db,do in product(range(6),repeat=3):
    if da+db+do!=5:continue
    x=ua+da;y=ub+db;z=uo+do
    E=shell(8,ua)+shell(8,da)+shell(4,ub)+shell(4,db)+F(x*(x-1),4)/a+F(y*(y-1),4)/b+x*y/(R+a+b)-4*x/(R-a)-8*y/(R-b)-z*ext+32/R-12*eps
    fa[x]=E if fa[x] is None else min(fa[x],E);fb[y]=E if fb[y] is None else min(fb[y],E);count+=1
  assert count==q['sector_count'];assert fa==list(map(F,q['A']['count_floor'])) and fb==list(map(F,q['B']['count_floor']))
  for floors,out in [(fa,q['A']),(fb,q['B'])]:
   base=min(floors);assert F(q['all_sector_floor'])==base
   for k,p in enumerate(out['probabilities'],1):
    bad=min(floors[:k]);assert F(p['bad_floor'])==bad
    v=max(F(0),(bad-U)/(bad-base)) if bad>base else F(0)
    assert 0<=v-F(p['prob_lower'])<F(1,10**12)
   slopes=[(floors[i]-floors[j])/F(j-i) for i in range(13) for j in range(i+1,13) if floors[i]>floors[j]]
   ex=max([F(0)]+[(min(x+v*j for j,x in enumerate(floors))-U)/v for v in slopes])
   assert 0<=ex-F(out['mean_count_lower'])<F(1,10**12)
  print(row['id'],a,'all sectors',count,'PASS')
