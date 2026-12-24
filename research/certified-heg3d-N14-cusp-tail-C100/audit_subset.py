"""Independent direct Slater-Condon pairwise exact contraction on sampled state subset."""
import itertools as it, json, subprocess, sys
from collections import Counter
from pathlib import Path
C=100; m=10
k=sorted((p for p in it.product(range(-m,m+1),repeat=3) if sum(x*x for x in p)<=C),key=lambda p:(sum(x*x for x in p),p));K=len(k)
raw=[tuple(map(int,l.split())) for l in open('pilot48/trial_C100.txt')]
base=sorted((r for r in raw if r[0]), key=lambda r:-abs(r[0]))[:60]
tail=sorted((r for r in raw if r[1]), key=lambda r:-abs(r[1]))[:300]
rows=base+tail
Path('audit_trial.txt').write_text(''.join(' '.join(map(str,r))+'\n' for r in rows))
# contract in separate directory, never overwrites full selected outputs.
Path('audit').mkdir(exist_ok=True)
subprocess.run(['../contract',str(C),'../audit_trial.txt'],cwd='audit',check=True)
kin=[0]*3;z=[0]*3;vs=[Counter() for _ in range(3)];terms=[0]*3
def same(i,j):return i//K==j//K
def diff(i,j):return sum((a-b)**2 for a,b in zip(k[i%K],k[j%K]))
def negsign(o,remove,create):
 d=list(o);s=1
 for i in remove:
  j=d.index(i);s*=(-1)**j;d.pop(j)
 for i in reversed(create):
  j=sum(x<i for x in d);s*=(-1)**j;d.insert(j,i)
 return s,d
for i,r in enumerate(rows):
 c0,c1,*o=r;c=c0+c1;typ=int(c1!=0);g=2*typ
 z[g]+=c*c;kin[g]+=c*c*sum(sum(x*x for x in k[a%K]) for a in o)
 for a,b in it.combinations(o,2):
  if same(a,b):vs[g][diff(a,b)]-=c*c
 for q in rows[:i]:
  b0,b1,*p=q;b=b0+b1;typ2=int(b1!=0)
  rm=sorted(set(o)-set(p));cr=sorted(set(p)-set(o))
  if len(rm)!=2:continue
  a,d=rm;e,f=cr
  x=diff(a,e) if same(a,e) and same(d,f) else 0
  y=diff(a,f) if same(a,f) and same(d,e) else 0
  if x==y:continue
  s,check=negsign(o,rm,cr);assert check==p
  g=typ+typ2;v=2*c*b*s
  if x:vs[g][x]+=v
  if y:vs[g][y]-=v
  terms[g]+=1
for i in range(3):
 l=Path(f'audit/contract{i}.txt').read_text().splitlines()
 assert list(map(int,l[0].split()))==[len(rows),z[i],kin[i]]
 assert {x:y for x,y in vs[i].items() if y}==dict(tuple(map(int,s.split())) for s in l[1:])
assert min(terms)>0,terms
print('independent direct pairwise exact check passed',len(rows),terms)
