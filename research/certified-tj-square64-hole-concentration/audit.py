from itertools import product,combinations
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
import json
E=json.loads(Path('rows.json').read_text())
old=next(r for r in json.loads(Path('physical_rows.json').read_text())['rows']if r['h']==8)
new=json.loads(Path('trial_rows.json').read_text())[0]
U={8:F(old['U']),14:F(new['E'])}
# Independent exact coordinate-inverse windows and mask list enumeration.
def windows(a,b):
 return {tuple(sorted(8*((r+y)%8)+(c+x)%8 for y in range(d)for x in range(w)))for w,d in {(a,b),(b,a)}for c,r in product(range(8),repeat=2)}
def bitlist(xs):return sum(1<<i for i in xs)
def masks(h,fams):
 out=set()
 for a,b,*k in fams:
  kk=k[0]if k else h
  for w in windows(a,b):
   rest=tuple(sorted(set(range(64))-set(w)))
   for j in range(kk,min(len(w),h)+1):
    inner=[bitlist(z)for z in combinations(w,j)];outer=[bitlist(z)for z in combinations(rest,h-j)]
    out.update(a|b for a in inner for b in outer)
 return out
neigh=[bitlist({8*((r+1)%8)+c,8*((r-1)%8)+c,8*r+(c+1)%8,8*r+(c-1)%8})for r,c in product(range(8),repeat=2)]
assert sum(x.bit_count()for x in neigh)==256
def holes(x):
 while x:
  b=x&-x;yield b.bit_length()-1;x-=b
def nexts(m):
 for i in holes(m):
  d=neigh[i]&~m
  while d:
   b=d&-d;d-=b;yield m^(1<<i)^b
def calc(h,fams):
 P=masks(h,fams);assert all(m.bit_count()==h for m in P)
 Q=Counter();minA=999;maxA=maxI=maxD=0;L=100000
 for m in P:
  twiceA=sum((neigh[i]&m).bit_count()for i in holes(m));assert twiceA%2==0
  A=twiceA//2;I=D=0
  for p in nexts(m):
   if p in P:I+=1
   else:D+=1;Q[p]+=1
  assert I+D==4*h-2*A
  minA=min(A,minA);maxA=max(A,maxA);maxI=max(I,maxI);maxD=max(D,maxD)
  L=min(L,-20*I-(2 if h==8 else 1)*(320-9*h+2*A))
 B=max(sum(Q.get(p,0)for p in nexts(m))for m in P)
 return dict(P=len(P),Q=len(Q),minA=minA,maxA=maxA,maxI=maxI,maxD=maxD,maxQ=max(Q.values()),Lint=L,B=B)
for row in E:
 h=row['h'];r=calc(h,row['fams']);assert all(row[k]==v for k,v in r.items())
 L=F(r['Lint'],20);g=L-U[h];assert F(row['anchor'])==U[h] and F(row['floor'])==L and F(row['gap'])==g
 if g>0:
  c=F(r['B'])/(r['B']+g*g);assert F(row['cap'])==c and row['strict']==(c<1)
  assert int(row['cap_outward_1e9'])==-((-c.numerator*10**9)//c.denominator)
 else:assert row['strict']==False and F(row['cap'])==1
 print(h,row['fams'],'P/Q',r['P'],r['Q'],'Lint/B',r['Lint'],r['B'],'cap',row.get('cap_outward_1e9','NONWIN'),flush=True)
assert sum(r['strict']for r in E)==11
print('all12 exact independent mask graph and rational caps PASS')
